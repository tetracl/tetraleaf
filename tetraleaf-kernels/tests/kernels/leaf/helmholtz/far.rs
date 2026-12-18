//! The device P2L and M2P of the Helmholtz family (Helmholtz CH7.3b) on the cube layout, in f64,
//! on the complex path (real and complex charges, real and complex k̂, multipoles of 1 and 2
//! planes) and Yukawa's real path, M2P with and without gradients, at the exact frames of X and W
//! lists formed from integer coordinates (P2L's target boxes on levels 2, 9 and 16, M2P's target
//! leaves on 2, 9 and 15), the X and W entries spread over every direction.
//!
//! Error measures (the contract of docs/helmholtz/tasks/CH7.3b.md, C = 10), against
//! `tetraleaf_ref::helmholtz::leaf::{p2l, m2p, p2l_yukawa, m2p_yukawa}` in f64, in the units the
//! host's operator uses (P2L the X leaf's, with the charges times r̂(t|s); M2P the target leaf's),
//! from zero outputs:
//! - **P2L**, per coefficient (the modulus over both planes, or the real difference):
//!   C u wₙ Σⱼ Qⱼ (((n + 1)² + N) |ĥₙ(xⱼ)| + |xⱼ| (|ĥₙ′(xⱼ)| + |ĥₙ(xⱼ)|)), with
//!   Qⱼ = |4π k̂| |qⱼ| r̂ e^{β − Im(k̂)ρⱼ} over every point of the row's entries (k̂ₙ and κ̂ on Yukawa);
//! - **M2P**, per target: the potential within
//!   C u |4π k̂| e Σₙ wₙ Sₙ (((n + 1)² + 2n + 1) |ĥₙ| + |x| (|ĥₙ′| + |ĥₙ|)), each gradient component
//!   within C u |4π k̂| e Σₙ wₙ Sₙ (|k̂| (((n + 1)² + 2n + 3) |ĥₙ′| + |x| |ĥₙ| + |x| |ĥₙ′|) +
//!   ((n + 1)³ + n(n + 1) + |x|) tₙ), tₙ = |ĥₙ|/r, summed over the row's entries;
//! - **bits**: as CH7.3a's (vectors, splits, repeats, the stride, the layouts and the potentials
//!   with gradients, adding into initial values), empty rows and calls, the refusals.

use std::f64::consts::PI;

use tetraleaf_kernels::SourceKind;
use tetraleaf_kernels::helmholtz_leaf::{
    HelmholtzLeafKind, HelmholtzLeafLevel, HelmholtzM2pInputs, HelmholtzP2lInputs, default_layout,
    helmholtz_m2p, helmholtz_p2l,
};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::view::{BoxCoordinates, IndexView, LeafCoordinates, PointOffsets};
use tetraleaf_kernels::{Device, DeviceFloat, KernelError};
use tetraleaf_math::radial::{hankel_h, modified_k};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace};

use super::{C, Cx, U, layouts, paths, points, reference, uniform};
use crate::common::{SplitMix64, assert_bits, assert_same, tests_on};

/// A box or leaf: its level and index.
pub(super) type Key = (u32, [u32; 3]);

/// A source leaf: its key, its points and its charges.
type SourceLeaf = (Key, Vec<[f64; 3]>, Vec<f64>);

/// A target leaf: its key and its targets.
type TargetLeaf = (Key, Vec<[f64; 3]>);

/// Component of ĉ(s|t), box s (level `ls`, index `is`) seen from box t, exact (CONVENTIONS
/// §3.13, "Relative frames").
fn centre(ls: u32, is: u32, lt: u32, it: u32) -> f64 {
    let big = ls.max(lt);
    let cs = i64::from((2 * is + 1) << (big - ls));
    let ct = i64::from((2 * it + 1) << (big - lt));
    (cs - ct) as f64 * 2f64.powi(lt as i32 - big as i32)
}

/// ĉ(s|t) and r̂(s|t) of box s seen from box t.
pub(super) fn frame_of(s: (u32, [u32; 3]), t: (u32, [u32; 3])) -> ([f64; 3], f64) {
    (
        std::array::from_fn(|k| centre(s.0, s.1[k], t.0, t.1[k])),
        2f64.powi(t.0 as i32 - s.0 as i32),
    )
}

/// Whether box a (level la) and box b (level lb ≥ la... any) touch: their closed cubes meet.
fn touch(a: (u32, [u32; 3]), b: (u32, [u32; 3])) -> bool {
    let big = a.0.max(b.0);
    (0..3).all(|k| {
        let (a0, a1) = (a.1[k] << (big - a.0), (a.1[k] + 1) << (big - a.0));
        let (b0, b1) = (b.1[k] << (big - b.0), (b.1[k] + 1) << (big - b.0));
        a0 <= b1 && b0 <= a1
    })
}

/// The X list of box t: leaves on the level above that touch t's parent but not t, at most
/// `most`, ascending.
pub(super) fn x_list(t: (u32, [u32; 3]), most: usize) -> Vec<(u32, [u32; 3])> {
    let parent = (t.0 - 1, t.1.map(|i| i / 2));
    let side = 1u32 << parent.0;
    let mut out = Vec::new();
    for dz in -1i64..=1 {
        for dy in -1i64..=1 {
            for dx in -1i64..=1 {
                let index = [dx, dy, dz];
                let c: Vec<i64> = (0..3).map(|k| i64::from(parent.1[k]) + index[k]).collect();
                if c.iter().any(|&x| x < 0 || x >= i64::from(side)) || (dx, dy, dz) == (0, 0, 0) {
                    continue;
                }
                let s = (parent.0, [c[0] as u32, c[1] as u32, c[2] as u32]);
                if !touch(s, t) {
                    out.push(s);
                }
            }
        }
    }
    spread(out, most)
}

/// At most `most` of `all`, spread evenly over it (so over every direction, not the first
/// octant the loops reach).
fn spread(all: Vec<Key>, most: usize) -> Vec<Key> {
    if all.len() <= most || most == 0 {
        return all.into_iter().take(most).collect();
    }
    (0..most).map(|i| all[i * all.len() / most]).collect()
}

/// The W list of leaf t: children of t's neighbours (on the level below) that do not touch t, at
/// most `most`.
fn w_list(t: (u32, [u32; 3]), most: usize) -> Vec<(u32, [u32; 3])> {
    let side = 1i64 << t.0;
    let mut out = Vec::new();
    for dz in -1i64..=1 {
        for dy in -1i64..=1 {
            for dx in -1i64..=1 {
                let c: Vec<i64> = (0..3)
                    .map(|k| i64::from(t.1[k]) + [dx, dy, dz][k])
                    .collect();
                if c.iter().any(|&x| x < 0 || x >= side) || (dx, dy, dz) == (0, 0, 0) {
                    continue;
                }
                for o in 0..8u32 {
                    let child = (
                        t.0 + 1,
                        std::array::from_fn(|k| 2 * c[k] as u32 + ((o >> k) & 1)),
                    );
                    if !touch(child, t) {
                        out.push(child);
                    }
                }
            }
        }
    }
    spread(out, most)
}

/// Target boxes (or leaves) of a level: two away from the domain's edge where it can.
pub(super) fn targets_on(level: u32) -> Vec<(u32, [u32; 3])> {
    match level {
        2 => vec![(2, [0, 0, 0]), (2, [3, 3, 0])],
        9 => vec![(9, [200, 301, 77]), (9, [11, 400, 260])],
        15 => vec![(15, [20_000, 1_235, 32_000]), (15, [7, 16_000, 25_555])],
        _ => vec![(16, [40_000, 1_235, 65_000]), (16, [7, 32_000, 51_111])],
    }
}

/// The stored form's s and β of `Level::new(k̂, 1/2)`, the units of P2L and M2P.
pub(super) fn half_level(kind: HelmholtzLeafKind) -> (Level<f64>, HelmholtzLeafLevel) {
    let k = match kind {
        HelmholtzLeafKind::Complex { k, .. } => Cx::new(k[0], k[1]),
        HelmholtzLeafKind::Yukawa { kappa, .. } => Cx::new(0.0, kappa),
    };
    let level = Level::new(k, 0.5);
    (
        level,
        HelmholtzLeafLevel {
            scale: level.scale(),
            damping: level.damping(),
        },
    )
}

/// One P2L call: rows the boxes `first_box..` of `level` (box 0 of the level a box of no row),
/// each with its X-list leaves.
struct P2lCase {
    kind: HelmholtzLeafKind,
    p: usize,
    q: usize,
    level: u32,
    /// The level's boxes (box 0 first, then the rows').
    boxes: Vec<[u32; 3]>,
    /// The leaves, their points and their w charges per point.
    leaves: Vec<SourceLeaf>,
    /// Row r: its entries (leaf indices).
    rows: Vec<Vec<u32>>,
}

impl P2lCase {
    fn new(rng: &mut SplitMix64, kind: HelmholtzLeafKind, p: usize, q: usize, level: u32) -> Self {
        let w = kind.charge_columns();
        let targets = targets_on(level);
        let mut boxes = vec![[0, 0, 0]];
        let mut leaves = Vec::new();
        let mut rows = Vec::new();
        let counts = [9, 0, 30, 1];
        for (i, t) in targets.iter().enumerate() {
            boxes.push(t.1);
            let mut row = Vec::new();
            for s in x_list(*t, 3 - i) {
                let n = counts[leaves.len() % counts.len()];
                let pts = points(rng, n);
                let charges = (0..n * w).map(|_| uniform(rng)).collect();
                row.push(leaves.len() as u32);
                leaves.push((s, pts, charges));
            }
            rows.push(row);
        }
        // A row without entries.
        boxes.push([0, 0, 1]);
        rows.push(Vec::new());
        Self {
            kind,
            p,
            q,
            level,
            boxes,
            leaves,
            rows,
        }
    }

    fn stride(&self) -> usize {
        (self.q + 1) * (self.q + 1)
    }

    fn block(&self) -> usize {
        self.kind.output_columns() / self.kind.local_planes()
            * self.kind.local_planes()
            * self.stride()
    }

    fn len(&self) -> usize {
        self.rows.len() * self.block()
    }
}

/// The box coordinates of every level up to `level`, `boxes` on `level`.
pub(super) fn box_levels(level: u32, boxes: &[[u32; 3]]) -> Vec<Vec<[u32; 3]>> {
    let mut levels = vec![Vec::new(); level as usize + 1];
    levels[level as usize] = boxes.to_vec();
    levels
}

/// Runs a P2L case from `initial`, split at `splits`.
fn run_p2l(
    device: &mut Device,
    case: &P2lCase,
    layout: LeafLayout,
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    let mut offsets = vec![0u32];
    let mut sources = Vec::new();
    for (_, pts, charges) in &case.leaves {
        offsets.push(offsets.last().unwrap() + pts.len() as u32);
        sources.extend(pts.iter().flatten());
        sources.extend(charges);
    }
    let keys: Vec<(u32, [u32; 3])> = case.leaves.iter().map(|l| l.0).collect();
    let boxes = BoxCoordinates::upload(device, &box_levels(case.level, &case.boxes))?;
    let leaves = LeafCoordinates::upload(device, &keys)?;
    let source_offsets = PointOffsets::upload(device, &offsets)?;
    let sources = device.upload(&sources)?;
    let mut out = device.upload(initial)?;
    let (_, level) = half_level(case.kind);
    let block = case.block();
    let mut bounds = vec![0];
    bounds.extend_from_slice(splits);
    bounds.push(case.rows.len());
    for pair in bounds.windows(2) {
        let rows = &case.rows[pair[0]..pair[1]];
        let row_offsets: Vec<u32> = std::iter::once(0)
            .chain(rows.iter().scan(0u32, |t, r| {
                *t += r.len() as u32;
                Some(*t)
            }))
            .collect();
        let entries: Vec<u32> = rows.iter().flatten().copied().collect();
        let view = IndexView::upload(device, &row_offsets, &entries, case.leaves.len())?;
        let inputs = HelmholtzP2lInputs {
            view: &view,
            box_level: case.level as usize,
            first_box: 1 + pair[0],
            boxes: &boxes,
            leaves: &leaves,
            source_offsets: &source_offsets,
            sources: sources.as_slice(),
            source_kind: SourceKind::Charges,
            kind: case.kind,
            level,
            degree: case.p,
            stride_degree: case.q,
        };
        helmholtz_p2l(
            device,
            layout,
            &inputs,
            out.slice_mut(pair[0] * block..pair[1] * block),
        )?;
    }
    let mut host = vec![0.0; initial.len()];
    device.download(out.as_slice(), &mut host)?;
    Ok(host)
}

/// The worst ratio (times C) of a P2L case against the reference, from zero locals.
fn check_p2l(device: &mut Device, case: &P2lCase, layout: LeafLayout) -> f64 {
    let initial = vec![0.0; case.len()];
    let got = run_p2l(device, case, layout, &initial, &[]).unwrap();
    let (p, stride, block) = (case.p, case.stride(), case.block());
    let len = (p + 1) * (p + 1);
    let (level, _) = half_level(case.kind);
    let (k, s, beta) = (level.k(), level.scale(), level.damping());
    let four_pi_k = 4.0 * PI * k.norm();
    let w = case.kind.charge_columns();
    let planes = case.kind.local_planes();
    let mut ws = Workspace::new(p);
    let mut worst: f64 = 0.0;
    let mut radial = vec![Cx::new(0.0, 0.0); p + 1];
    let mut derivative = vec![Cx::new(0.0, 0.0); p + 1];
    let mut real = vec![0.0; p + 1];
    let mut real_d = vec![0.0; p + 1];
    for (r, row) in case.rows.iter().enumerate() {
        let t = (case.level, case.boxes[1 + r]);
        for v in 0..case.kind.output_columns() / planes {
            let first = r * block + v * planes * stride;
            let mut local = vec![0.0; planes * len];
            let mut magnitude = vec![0.0; p + 1];
            let n_all: usize = row.iter().map(|&j| case.leaves[j as usize].1.len()).sum();
            for &j in row {
                let (key, pts, charges) = &case.leaves[j as usize];
                let (c, ratio) = frame_of(t, *key);
                let frame = Frame::new(c, ratio);
                let n_s = pts.len();
                match case.kind {
                    HelmholtzLeafKind::Complex { charges: cc, .. } => {
                        let q: Vec<Cx> = (0..n_s)
                            .map(|i| {
                                let a = charges[i * w + cc * v];
                                let b = if cc == 2 {
                                    charges[i * w + cc * v + 1]
                                } else {
                                    0.0
                                };
                                Cx::new(a * ratio, b * ratio)
                            })
                            .collect();
                        reference::p2l(p, &level, &frame, pts, &q, &mut ws, &mut local);
                        for (y, qj) in pts.iter().zip(&q) {
                            let rho: [f64; 3] = std::array::from_fn(|i| y[i] - c[i]);
                            let rr = rho[0].hypot(rho[1]).hypot(rho[2]);
                            let x = k * rr;
                            hankel_h(x, s, &mut radial, Some(&mut derivative));
                            let e = (beta - k.im * rr).exp();
                            for n in 0..=p {
                                let n1 = (n + 1) as f64;
                                let (h, dh) = (radial[n].norm(), derivative[n].norm());
                                magnitude[n] += four_pi_k
                                    * qj.norm()
                                    * e
                                    * ((n1 * n1 + n_all as f64) * h + x.norm() * (dh + h));
                            }
                        }
                    }
                    HelmholtzLeafKind::Yukawa { kappa, .. } => {
                        let q: Vec<f64> = (0..n_s).map(|i| charges[i * w + v] * ratio).collect();
                        reference::p2l_yukawa(p, &level, &frame, pts, &q, &mut ws, &mut local);
                        for (y, qj) in pts.iter().zip(&q) {
                            let rho: [f64; 3] = std::array::from_fn(|i| y[i] - c[i]);
                            let rr = rho[0].hypot(rho[1]).hypot(rho[2]);
                            let x = kappa * rr;
                            modified_k(x, s, &mut real, Some(&mut real_d));
                            let e = (beta - x).exp();
                            for n in 0..=p {
                                let n1 = (n + 1) as f64;
                                let (h, dh) = (real[n].abs(), real_d[n].abs());
                                magnitude[n] += 4.0
                                    * PI
                                    * kappa
                                    * qj.abs()
                                    * e
                                    * ((n1 * n1 + n_all as f64) * h + x * (dh + h));
                            }
                        }
                    }
                }
            }
            for (n, size) in magnitude.iter().enumerate() {
                let bound =
                    C * U * ((2 * n + 1) as f64 / (4.0 * PI)).sqrt() * size + f64::MIN_POSITIVE;
                for i in n * n..(n + 1) * (n + 1) {
                    let at = first + i;
                    let d = if planes == 2 {
                        Cx::new(got[at] - local[i], got[at + stride] - local[len + i]).norm()
                    } else {
                        (got[at] - local[i]).abs()
                    };
                    assert!(
                        got[at].is_finite() && d <= bound,
                        "p2l {:?} p = {p} level {}: row {r} vector {v} slot {i}: {} against {}, \
                         bound {bound:e}",
                        case.kind,
                        case.level,
                        got[at],
                        local[i]
                    );
                    worst = worst.max(d / bound * C);
                }
            }
        }
    }
    worst
}

/// One M2P call: rows the target leaves `1..` (leaf 0 no row), each with its W-list boxes on
/// the level below, whose multipoles are random of order one.
struct M2pCase {
    kind: HelmholtzLeafKind,
    p: usize,
    q: usize,
    level: u32,
    /// The target leaves and their targets.
    leaves: Vec<TargetLeaf>,
    /// The boxes of the level below.
    boxes: Vec<[u32; 3]>,
    /// Row r (leaf 1 + r): its entries (box indices).
    rows: Vec<Vec<u32>>,
    multipoles: Vec<f64>,
}

impl M2pCase {
    /// The case on `level`; with `from_p2m` the multipoles are the reference P2M's.
    fn new(
        rng: &mut SplitMix64,
        kind: HelmholtzLeafKind,
        (p, q): (usize, usize),
        level: u32,
        from_p2m: bool,
    ) -> Self {
        let mut leaves = vec![((level, [0, 0, 0]), points(rng, 2))];
        let mut boxes = Vec::new();
        let mut rows = Vec::new();
        let counts = [17, 9];
        for (i, t) in targets_on(level).into_iter().enumerate() {
            leaves.push((t, points(rng, counts[i % counts.len()])));
            let mut row = Vec::new();
            for b in w_list(t, 3 + i) {
                row.push(boxes.len() as u32);
                boxes.push(b.1);
            }
            rows.push(row);
        }
        // A row without entries.
        leaves.push(((level, [0, 1, 0]), points(rng, 3)));
        rows.push(Vec::new());
        let stride = (q + 1) * (q + 1);
        let block = kind.output_columns() / kind.local_planes() * kind.multipole_planes() * stride;
        let multipoles = (0..boxes.len() * block).map(|_| uniform(rng)).collect();
        let mut case = Self {
            kind,
            p,
            q,
            level,
            leaves,
            boxes,
            rows,
            multipoles,
        };
        if from_p2m {
            case.multipoles_from_p2m(rng);
        }
        case
    }

    /// Replaces the multipoles by the reference P2M's of 12 random points and charges in each
    /// box, in the box's units (k̂ / 2: the box lies a level below the leaf), as the FMM forms
    /// them: their coefficients fall off beyond k̂ a as the radial functions do, unlike random
    /// ones, whose terms at the large degrees dwarf their sum.
    fn multipoles_from_p2m(&mut self, rng: &mut SplitMix64) {
        let p = self.p;
        let len = (p + 1) * (p + 1);
        let (stride, block) = (self.stride(), self.block());
        let planes = self.kind.multipole_planes();
        let (half, _) = half_level(self.kind);
        let level = Level::new(half.k() * 0.5, 1.0);
        let frame = Frame::new([0.0; 3], 1.0);
        let mut ws = Workspace::new(p);
        self.multipoles.fill(0.0);
        for b in 0..self.boxes.len() {
            for v in 0..self.kind.output_columns() / self.kind.local_planes() {
                let pts = points(rng, 12);
                let first = b * block + v * planes * stride;
                match self.kind {
                    HelmholtzLeafKind::Yukawa { .. } => {
                        let q: Vec<f64> = (0..12).map(|_| uniform(rng)).collect();
                        let mut m = vec![0.0; len];
                        reference::p2m_yukawa(p, &level, &frame, &pts, &q, &mut ws, &mut m);
                        self.multipoles[first..first + len].copy_from_slice(&m);
                    }
                    HelmholtzLeafKind::Complex { .. } => {
                        let q: Vec<Cx> = (0..12)
                            .map(|_| {
                                let im = if planes == 2 { uniform(rng) } else { 0.0 };
                                Cx::new(uniform(rng), im)
                            })
                            .collect();
                        let mut m = vec![0.0; 2 * len];
                        reference::p2m(p, &level, &frame, &pts, &q, &mut ws, &mut m);
                        for a in 0..planes {
                            self.multipoles[first + a * stride..first + a * stride + len]
                                .copy_from_slice(&m[a * len..(a + 1) * len]);
                        }
                    }
                }
            }
        }
    }

    fn stride(&self) -> usize {
        (self.q + 1) * (self.q + 1)
    }

    fn block(&self) -> usize {
        self.kind.output_columns() / self.kind.local_planes()
            * self.kind.multipole_planes()
            * self.stride()
    }

    fn per_point(&self, gradients: bool) -> usize {
        self.kind.output_columns() * if gradients { 4 } else { 1 }
    }

    fn output_len(&self, gradients: bool) -> usize {
        self.per_point(gradients) * self.leaves.iter().map(|l| l.1.len()).sum::<usize>()
    }

    fn chunk(&self, leaf: usize, gradients: bool) -> usize {
        self.per_point(gradients) * self.leaves[..leaf].iter().map(|l| l.1.len()).sum::<usize>()
    }
}

/// Runs an M2P case from `initial`, split at `splits`.
fn run_m2p(
    device: &mut Device,
    case: &M2pCase,
    layout: LeafLayout,
    gradients: bool,
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    let mut offsets = vec![0u32];
    let mut input = Vec::new();
    for (_, t) in &case.leaves {
        offsets.push(offsets.last().unwrap() + t.len() as u32);
        input.extend(t.iter().flatten());
    }
    let keys: Vec<(u32, [u32; 3])> = case.leaves.iter().map(|l| l.0).collect();
    let boxes = BoxCoordinates::upload(device, &box_levels(case.level + 1, &case.boxes))?;
    let leaves = LeafCoordinates::upload(device, &keys)?;
    let target_offsets = PointOffsets::upload(device, &offsets)?;
    let input = device.upload(&input)?;
    let multipoles = device.upload(&case.multipoles)?;
    let mut out = device.upload(initial)?;
    let (_, level) = half_level(case.kind);
    let mut bounds = vec![0];
    bounds.extend_from_slice(splits);
    bounds.push(case.rows.len());
    for pair in bounds.windows(2) {
        let rows = &case.rows[pair[0]..pair[1]];
        let row_offsets: Vec<u32> = std::iter::once(0)
            .chain(rows.iter().scan(0u32, |t, r| {
                *t += r.len() as u32;
                Some(*t)
            }))
            .collect();
        let entries: Vec<u32> = rows.iter().flatten().copied().collect();
        let view = IndexView::upload(device, &row_offsets, &entries, case.boxes.len().max(1))?;
        let inputs = HelmholtzM2pInputs {
            view: &view,
            box_level: case.level as usize + 1,
            first_leaf: 1 + pair[0],
            boxes: &boxes,
            leaves: &leaves,
            target_offsets: &target_offsets,
            target_input: input.as_slice(),
            kind: case.kind,
            level,
            degree: case.p,
            stride_degree: case.q,
        };
        helmholtz_m2p(
            device,
            layout,
            gradients,
            &inputs,
            multipoles.as_slice(),
            out.as_slice_mut(),
        )?;
    }
    let mut host = vec![0.0; initial.len()];
    device.download(out.as_slice(), &mut host)?;
    Ok(host)
}

/// The worst ratios (times C) of an M2P case against the reference, the potentials' and the
/// gradients', from zero outputs.
fn check_m2p(
    device: &mut Device,
    case: &M2pCase,
    layout: LeafLayout,
    gradients: bool,
) -> (f64, f64) {
    let initial = vec![0.0; case.output_len(gradients)];
    let got = run_m2p(device, case, layout, gradients, &initial, &[]).unwrap();
    let p = case.p;
    let len = (p + 1) * (p + 1);
    let (level, _) = half_level(case.kind);
    let (k, s, beta) = (level.k(), level.scale(), level.damping());
    let o = case.kind.output_columns();
    let yukawa = matches!(case.kind, HelmholtzLeafKind::Yukawa { .. });
    let planes = case.kind.multipole_planes();
    let mut ws = Workspace::new(p);
    let mut worst = [0.0f64; 2];
    let mut radial = vec![Cx::new(0.0, 0.0); p + 1];
    let mut derivative = vec![Cx::new(0.0, 0.0); p + 1];
    let mut real = vec![0.0; p + 1];
    let mut real_d = vec![0.0; p + 1];
    for (r, row) in case.rows.iter().enumerate() {
        let leaf = 1 + r;
        let (key, targets) = &case.leaves[leaf];
        let nt = targets.len();
        let chunk = case.chunk(leaf, gradients);
        for v in 0..o / case.kind.local_planes() {
            let col = if yukawa { v } else { 2 * v };
            let mut phi = vec![Cx::new(0.0, 0.0); nt];
            let mut grad = vec![[Cx::new(0.0, 0.0); 3]; nt];
            let mut phi_r = vec![0.0; nt];
            let mut grad_r = vec![[0.0; 3]; nt];
            let mut b_phi = vec![0.0; nt];
            let mut b_grad = vec![0.0; nt];
            for &b in row {
                let (c, ratio) = frame_of((case.level + 1, case.boxes[b as usize]), *key);
                let frame = Frame::new(c, ratio);
                let first = b as usize * case.block() + v * planes * case.stride();
                let mut m = vec![0.0; if yukawa { len } else { 2 * len }];
                for a in 0..planes {
                    m[a * len..(a + 1) * len].copy_from_slice(
                        &case.multipoles
                            [first + a * case.stride()..first + a * case.stride() + len],
                    );
                }
                let size: Vec<f64> = (0..=p)
                    .map(|n| {
                        (n * n..(n + 1) * (n + 1))
                            .map(|i| {
                                if yukawa {
                                    m[i].abs()
                                } else {
                                    Cx::new(m[i], m[len + i]).norm()
                                }
                            })
                            .sum()
                    })
                    .collect();
                if yukawa {
                    reference::m2p_yukawa(
                        p,
                        &level,
                        &frame,
                        &m,
                        targets,
                        &mut ws,
                        &mut phi_r,
                        gradients.then_some(&mut grad_r[..]),
                    );
                } else {
                    reference::m2p(
                        p,
                        &level,
                        &frame,
                        &m,
                        targets,
                        &mut ws,
                        &mut phi,
                        gradients.then_some(&mut grad[..]),
                    );
                }
                for (i, x) in targets.iter().enumerate() {
                    let vv: [f64; 3] = std::array::from_fn(|a| x[a] - c[a]);
                    let rr = vv[0].hypot(vv[1]).hypot(vv[2]);
                    let (kn, xn, e) = if yukawa {
                        let kappa = k.im;
                        modified_k(kappa * rr, s, &mut real, Some(&mut real_d));
                        for n in 0..=p {
                            radial[n] = Cx::new(real[n], 0.0);
                            derivative[n] = Cx::new(real_d[n], 0.0);
                        }
                        (kappa, kappa * rr, (beta - kappa * rr).exp())
                    } else {
                        hankel_h(k * rr, s, &mut radial, Some(&mut derivative));
                        (k.norm(), (k * rr).norm(), (beta - k.im * rr).exp())
                    };
                    let scale = 4.0 * PI * kn * e;
                    for n in 0..=p {
                        let wn = ((2 * n + 1) as f64 / (4.0 * PI)).sqrt() * size[n];
                        let (h, dh) = (radial[n].norm(), derivative[n].norm());
                        let t = h / rr;
                        let n1 = (n + 1) as f64;
                        b_phi[i] +=
                            scale * wn * ((n1 * n1 + (2 * n + 1) as f64) * h + xn * (dh + h));
                        b_grad[i] += scale
                            * wn
                            * (kn * ((n1 * n1 + (2 * n + 3) as f64) * dh + xn * h + xn * dh)
                                + (n1 * n1 * n1 + (n * (n + 1)) as f64 + xn) * t);
                    }
                }
            }
            for i in 0..nt {
                let mut values = vec![(
                    chunk + col * nt + i,
                    if yukawa {
                        Cx::new(phi_r[i], 0.0)
                    } else {
                        phi[i]
                    },
                    b_phi[i],
                )];
                if gradients {
                    for a in 0..3 {
                        values.push((
                            chunk + o * nt + 3 * (col * nt + i) + a,
                            if yukawa {
                                Cx::new(grad_r[i][a], 0.0)
                            } else {
                                grad[i][a]
                            },
                            b_grad[i],
                        ));
                    }
                }
                for (kk, (at, want, b)) in values.into_iter().enumerate() {
                    let bound = C * U * b + f64::MIN_POSITIVE;
                    let d = if yukawa {
                        (got[at] - want.re).abs()
                    } else {
                        let im = if kk == 0 { at + nt } else { at + 3 * nt };
                        Cx::new(got[at] - want.re, got[im] - want.im).norm()
                    };
                    assert!(
                        got[at].is_finite() && d <= bound,
                        "m2p {:?} p = {p} level {}: leaf {leaf} target {i} vector {v} value {kk}: \
                         {} against {}, bound {bound:e}",
                        case.kind,
                        case.level,
                        got[at],
                        want.re
                    );
                    let w = &mut worst[usize::from(kk > 0)];
                    *w = w.max(d / bound * C);
                }
            }
        }
    }
    (worst[0], worst[1])
}

/// P2L against the reference on every path, degree, level and layout.
fn p2l_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7311);
    let mut worst: f64 = 0.0;
    for level in [2, 9, 16] {
        for p in [0, 1, 8, 20, 30, 45, 62] {
            for kind in paths(1) {
                if kind.multipole_planes() == 1 {
                    continue;
                }
                let case = P2lCase::new(&mut rng, kind, p, p, level);
                for layout in layouts(device, p, false) {
                    worst = worst.max(check_p2l(device, &case, layout));
                }
            }
        }
    }
    println!("p2l: worst {worst:.3} of the contract's C = {C}");
}

/// M2P against the reference on every path, degree, level and layout, with and without
/// gradients.
fn m2p_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7312);
    let (mut plain, mut phi, mut grad): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for level in [2, 9, 15] {
        for p in [0, 1, 8, 20, 30, 45, 62] {
            for kind in paths(1) {
                let case = M2pCase::new(&mut rng, kind, (p, p), level, false);
                for layout in layouts(device, p, false) {
                    plain = plain.max(check_m2p(device, &case, layout, false).0);
                    let (a, b) = check_m2p(device, &case, layout, true);
                    phi = phi.max(a);
                    grad = grad.max(b);
                }
            }
        }
    }
    println!(
        "m2p: worst {plain:.3} (potential only); with gradients {phi:.3} (potential), {grad:.3} \
         (gradient) of C = {C}"
    );
}

/// The large degrees: p = 120, 245 and 300 at k̂ = 62, 125 and 150 in the points' units.
fn far_large_degrees(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7313);
    let (mut worst_l, mut worst_m, mut worst_top): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for (p, k) in [(120, 62.0), (245, 125.0), (300, 150.0)] {
        for kind in [
            HelmholtzLeafKind::Complex {
                k: [k, 0.0],
                charges: 2,
                vectors: 1,
                multipole_planes: 2,
            },
            HelmholtzLeafKind::Complex {
                k: [k, 1.0],
                charges: 1,
                vectors: 1,
                multipole_planes: 2,
            },
            HelmholtzLeafKind::Yukawa {
                kappa: k,
                columns: 1,
            },
        ] {
            let layout = default_layout(device.info(), p);
            let case = P2lCase::new(&mut rng, kind, p, p, 9);
            worst_l = worst_l.max(check_p2l(device, &case, layout));
            let case = M2pCase::new(&mut rng, kind, (p, p), 9, true);
            let (a, b) = check_m2p(device, &case, layout, true);
            worst_m = worst_m.max(a).max(b);
            // Only the top five degrees nonzero, of order one: the terms the capacities hold,
            // without the lower degrees' sum to hide them.
            let mut top = M2pCase::new(&mut rng, kind, (p, p), 9, false);
            let stride = top.stride();
            for plane in top.multipoles.chunks_mut(stride) {
                plane[..(p - 4) * (p - 4)].fill(0.0);
            }
            let (a, b) = check_m2p(device, &top, layout, true);
            worst_top = worst_top.max(a).max(b);
        }
    }
    // At these degrees the contract's (n + 1)² weights make M2P's bound loose: the ratio is
    // printed in full.
    println!(
        "far large degrees: p2l worst {worst_l:.3e}, m2p worst {worst_m:.3e} (P2M's multipoles), \
         {worst_top:.3e} (the top five degrees) of C = {C}"
    );
}

/// Several vectors, splits, repeats, the stride, the layouts, the potentials with gradients and
/// adding, bit for bit.
fn far_identities(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7314);
    let p = 10;
    let layout = default_layout(device.info(), p);
    for kind in [
        HelmholtzLeafKind::Complex {
            k: [2.0, 0.5],
            charges: 2,
            vectors: 3,
            multipole_planes: 2,
        },
        HelmholtzLeafKind::Complex {
            k: [3.0, 0.0],
            charges: 1,
            vectors: 2,
            multipole_planes: 1,
        },
        HelmholtzLeafKind::Yukawa {
            kappa: 4.0,
            columns: 2,
        },
    ] {
        let one = match kind {
            HelmholtzLeafKind::Complex {
                k,
                charges,
                multipole_planes,
                ..
            } => HelmholtzLeafKind::Complex {
                k,
                charges,
                vectors: 1,
                multipole_planes,
            },
            HelmholtzLeafKind::Yukawa { kappa, .. } => {
                HelmholtzLeafKind::Yukawa { kappa, columns: 1 }
            }
        };
        let m = kind.output_columns() / kind.local_planes();
        // P2L.
        if kind.multipole_planes() == 2 || matches!(kind, HelmholtzLeafKind::Yukawa { .. }) {
            let case = P2lCase::new(&mut rng, kind, p, p, 9);
            let initial: Vec<f64> = (0..case.len()).map(|_| uniform(&mut rng)).collect();
            let whole = run_p2l(device, &case, layout, &initial, &[]).unwrap();
            let again = run_p2l(device, &case, layout, &initial, &[]).unwrap();
            assert_bits("p2l: repeated launches", &again, &whole);
            let rows: Vec<usize> = (1..case.rows.len()).collect();
            let split = run_p2l(device, &case, layout, &initial, &rows).unwrap();
            assert_bits("p2l: a call split at every row", &split, &whole);
            for other in layouts(device, p, true) {
                let got = run_p2l(device, &case, other, &initial, &[]).unwrap();
                assert_same("p2l: the layouts", &got, &whole);
            }
            let zeros = vec![0.0; case.len()];
            let from_zero = run_p2l(device, &case, layout, &zeros, &[]).unwrap();
            let most = case.leaves.iter().map(|l| l.1.len()).sum::<usize>() as f64;
            for ((g, z), i) in whole.iter().zip(&from_zero).zip(&initial) {
                let limit = 2.0 * (most + 1.0) * U * (i.abs() + z.abs()) + f64::MIN_POSITIVE;
                assert!(
                    (g - (z + i)).abs() <= limit,
                    "p2l adds: {g} against {z} + {i}"
                );
            }
            // Vector v of m against the one-vector launch.
            let w = kind.charge_columns();
            let c = w / m;
            for v in 0..m {
                let single_case = P2lCase {
                    kind: one,
                    p,
                    q: p,
                    level: case.level,
                    boxes: case.boxes.clone(),
                    leaves: case
                        .leaves
                        .iter()
                        .map(|(key, pts, q)| {
                            let n = pts.len();
                            let column = (0..n)
                                .flat_map(|i| q[i * w + c * v..i * w + c * (v + 1)].to_vec())
                                .collect();
                            (*key, pts.clone(), column)
                        })
                        .collect(),
                    rows: case.rows.clone(),
                };
                let zeros = vec![0.0; single_case.len()];
                let single = run_p2l(device, &single_case, layout, &zeros, &[]).unwrap();
                let (b1, bm) = (single_case.block(), case.block());
                for r in 0..case.rows.len() {
                    assert_bits(
                        "p2l: vector v of m against the one-vector launch",
                        &from_zero[r * bm + v * b1..r * bm + (v + 1) * b1],
                        &single[r * b1..(r + 1) * b1],
                    );
                }
            }
            // The stride: q = p + 2, the first degrees the narrow launch's, the rest untouched.
            let wide = P2lCase {
                q: p + 2,
                boxes: case.boxes.clone(),
                leaves: case.leaves.clone(),
                rows: case.rows.clone(),
                ..case
            };
            let start: Vec<f64> = (0..wide.len()).map(|_| uniform(&mut rng)).collect();
            let moved = run_p2l(device, &wide, layout, &start, &[]).unwrap();
            let zeros = vec![0.0; wide.len()];
            let from_zero_wide = run_p2l(device, &wide, layout, &zeros, &[]).unwrap();
            let (len, sw, sn) = ((p + 1) * (p + 1), wide.stride(), (p + 1) * (p + 1));
            for r in 0..wide.rows.len() {
                for a in 0..wide.block() / sw {
                    let g = r * wide.block() + a * sw;
                    let n = r * (wide.block() / sw) * sn + a * sn;
                    assert_bits(
                        "p2l: the first degrees at stride q > p",
                        &from_zero_wide[g..g + len],
                        &from_zero[n..n + len],
                    );
                    assert_bits(
                        "p2l: the slots beyond the first degrees",
                        &moved[g + len..g + sw],
                        &start[g + len..g + sw],
                    );
                }
            }
        }
        // M2P.
        let case = M2pCase::new(&mut rng, kind, (p, p), 9, false);
        for gradients in [false, true] {
            let initial: Vec<f64> = (0..case.output_len(gradients))
                .map(|_| uniform(&mut rng))
                .collect();
            let whole = run_m2p(device, &case, layout, gradients, &initial, &[]).unwrap();
            let again = run_m2p(device, &case, layout, gradients, &initial, &[]).unwrap();
            assert_bits("m2p: repeated launches", &again, &whole);
            let rows: Vec<usize> = (1..case.rows.len()).collect();
            let split = run_m2p(device, &case, layout, gradients, &initial, &rows).unwrap();
            assert_bits("m2p: a call split at every row", &split, &whole);
            for other in layouts(device, p, true) {
                let got = run_m2p(device, &case, other, gradients, &initial, &[]).unwrap();
                assert_same("m2p: the layouts", &got, &whole);
            }
            let zeros = vec![0.0; case.output_len(gradients)];
            let from_zero = run_m2p(device, &case, layout, gradients, &zeros, &[]).unwrap();
            for ((g, z), i) in whole.iter().zip(&from_zero).zip(&initial) {
                let limit = 2.0 * U * (i.abs() + z.abs()) + f64::MIN_POSITIVE;
                assert!(
                    (g - (z + i)).abs() <= limit,
                    "m2p adds: {g} against {z} + {i}"
                );
            }
            // Vector v of m against the one-vector launch.
            let planes = kind.multipole_planes();
            let stride = case.stride();
            for v in 0..m {
                let single_case = M2pCase {
                    kind: one,
                    p,
                    q: p,
                    level: case.level,
                    leaves: case.leaves.clone(),
                    boxes: case.boxes.clone(),
                    rows: case.rows.clone(),
                    multipoles: case
                        .multipoles
                        .chunks(case.block())
                        .flat_map(|b| b[v * planes * stride..(v + 1) * planes * stride].to_vec())
                        .collect(),
                };
                let zeros = vec![0.0; single_case.output_len(gradients)];
                let single = run_m2p(device, &single_case, layout, gradients, &zeros, &[]).unwrap();
                let (o1, om) = (one.output_columns(), kind.output_columns());
                for (leaf, (_, t)) in case.leaves.iter().enumerate() {
                    let nt = t.len();
                    let (c1, cm) = (
                        single_case.chunk(leaf, gradients),
                        case.chunk(leaf, gradients),
                    );
                    let first = v * o1;
                    assert_bits(
                        "m2p: vector v's potentials against the one-vector launch",
                        &from_zero[cm + first * nt..cm + (first + o1) * nt],
                        &single[c1..c1 + o1 * nt],
                    );
                    if gradients {
                        assert_bits(
                            "m2p: vector v's gradients against the one-vector launch",
                            &from_zero[cm + om * nt + 3 * first * nt
                                ..cm + om * nt + 3 * (first + o1) * nt],
                            &single[c1 + o1 * nt..c1 + o1 * nt + 3 * o1 * nt],
                        );
                    }
                }
            }
        }
        // The potentials with gradients are those without.
        let zeros = vec![0.0; case.output_len(false)];
        let plain = run_m2p(device, &case, layout, false, &zeros, &[]).unwrap();
        let zeros = vec![0.0; case.output_len(true)];
        let with = run_m2p(device, &case, layout, true, &zeros, &[]).unwrap();
        let o = kind.output_columns();
        for (leaf, (_, t)) in case.leaves.iter().enumerate() {
            let nt = t.len();
            let (a, b) = (case.chunk(leaf, false), case.chunk(leaf, true));
            assert_same(
                "m2p: the potentials with gradients",
                &with[b..b + o * nt],
                &plain[a..a + o * nt],
            );
        }
        // The stride: the multipoles at q = p + 2 with the first degrees the narrow ones.
        let (sn, sw) = (case.stride(), (p + 3) * (p + 3));
        let mut wide_multipoles = Vec::new();
        for b in case.multipoles.chunks(case.block()) {
            for plane in b.chunks(sn) {
                wide_multipoles.extend_from_slice(plane);
                wide_multipoles.extend((sn..sw).map(|_| uniform(&mut rng)));
            }
        }
        let wide = M2pCase {
            q: p + 2,
            leaves: case.leaves.clone(),
            boxes: case.boxes.clone(),
            rows: case.rows.clone(),
            multipoles: wide_multipoles,
            ..case
        };
        let zeros = vec![0.0; case.output_len(true)];
        let got = run_m2p(device, &wide, layout, true, &zeros, &[]).unwrap();
        assert_bits("m2p: the first degrees at stride q > p", &got, &with);
    }
}

/// Empty calls launch nothing; the refusals.
fn far_empty_and_refusals(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7315);
    let p = 4;
    let kind = HelmholtzLeafKind::Complex {
        k: [1.0, 0.0],
        charges: 1,
        vectors: 1,
        multipole_planes: 2,
    };
    let layout = default_layout(device.info(), p);
    let mut case = P2lCase::new(&mut rng, kind, p, p, 9);
    case.rows.iter_mut().for_each(Vec::clear);
    let initial: Vec<f64> = (0..case.len()).map(|_| uniform(&mut rng)).collect();
    let launches = device.counters().launches;
    let got = run_p2l(device, &case, layout, &initial, &[]).unwrap();
    assert_eq!(
        device.counters().launches,
        launches,
        "p2l: an empty call launches"
    );
    assert_bits("p2l: an empty call", &got, &initial);
    let mut case = M2pCase::new(&mut rng, kind, (p, p), 9, false);
    case.rows.iter_mut().for_each(Vec::clear);
    let initial: Vec<f64> = (0..case.output_len(true))
        .map(|_| uniform(&mut rng))
        .collect();
    let launches = device.counters().launches;
    let got = run_m2p(device, &case, layout, true, &initial, &[]).unwrap();
    assert_eq!(
        device.counters().launches,
        launches,
        "m2p: an empty call launches"
    );
    assert_bits("m2p: an empty call", &got, &initial);
    // Refusals: a cube of no units and a degree above the largest.
    let case = P2lCase::new(&mut rng, kind, p, p, 9);
    let initial = vec![0.0; case.len()];
    let refused = run_p2l(
        device,
        &case,
        LeafLayout::Cube { units: 0, tile: 0 },
        &initial,
        &[],
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "p2l: a cube of no units: {refused:?}"
    );
    let high = P2lCase::new(&mut rng, kind, 511, 511, 9);
    let initial = vec![0.0; high.len()];
    let refused = run_p2l(device, &high, layout, &initial, &[]);
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "p2l: degree 511: {refused:?}"
    );
    let case = M2pCase::new(&mut rng, kind, (p, p), 9, false);
    let initial = vec![0.0; case.output_len(false)];
    let refused = run_m2p(
        device,
        &case,
        LeafLayout::Cube { units: 0, tile: 0 },
        false,
        &initial,
        &[],
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "m2p: a cube of no units: {refused:?}"
    );
    // q < p panics.
    let short = P2lCase::new(&mut rng, kind, p, p - 1, 9);
    let initial = vec![0.0; short.len()];
    let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_p2l(device, &short, layout, &initial, &[])
    }));
    assert!(caught.is_err(), "p2l: q < p must panic");
    let short = M2pCase::new(&mut rng, kind, (p, p - 1), 9, false);
    let initial = vec![0.0; short.output_len(false)];
    let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_m2p(device, &short, layout, false, &initial, &[])
    }));
    assert!(caught.is_err(), "m2p: q < p must panic");
    let high = M2pCase::new(&mut rng, kind, (511, 511), 2, false);
    let initial = vec![0.0; high.output_len(false)];
    let refused = run_m2p(device, &high, layout, false, &initial, &[]);
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "m2p: degree 511: {refused:?}"
    );
    // f32 (Helmholtz CH7.7, refused before it): the same small P2L and M2P run in f32 and agree
    // with f64's within the contract's C (p + 1) u of f32, relative to the largest value (C = 10).
    let wide = small_p2l_m2p::<f64>(device, layout, kind, p);
    let narrow = small_p2l_m2p::<f32>(device, layout, kind, p);
    let bound = 10.0 * (p + 1) as f64 * f64::from(f32::EPSILON);
    for (what, (a, b)) in ["p2l", "m2p"]
        .into_iter()
        .zip([(&narrow.0, &wide.0), (&narrow.1, &wide.1)])
    {
        let scale = b.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        let worst = a
            .iter()
            .zip(b.iter())
            .fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        assert!(
            scale > 0.0 && worst <= bound * scale,
            "{what}: f32 {worst:e} from f64 of {scale:e}"
        );
        println!(
            "  {what} in f32: {:.2e} of the largest value from f64's (bound {bound:.1e})",
            worst / scale
        );
    }
}

/// One source's P2L at degree `p` in `T` into a box one level above its leaf, and a fixed
/// multipole's M2P at one target (Helmholtz CH7.7), downloaded in f64: the small calls of
/// [`far_empty_and_refusals`].
fn small_p2l_m2p<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    kind: HelmholtzLeafKind,
    p: usize,
) -> (Vec<f64>, Vec<f64>) {
    let round = |values: &[f64]| values.iter().map(|&x| T::round_from(x)).collect::<Vec<T>>();
    let zero = T::round_from(0.0);
    let count = match kind {
        HelmholtzLeafKind::Complex { vectors, .. } => vectors,
        HelmholtzLeafKind::Yukawa { columns, .. } => columns,
    };
    let n = (p + 1) * (p + 1);
    let mut point = vec![0.1, 0.2, 0.3];
    point.extend((0..kind.charge_columns()).map(|c| 1.0 - 0.5 * c as f64));
    let boxes = BoxCoordinates::upload(device, &[vec![[0, 0, 0]], vec![[0, 0, 0]]]).unwrap();
    let leaves = LeafCoordinates::upload(device, &[(0, [0, 0, 0])]).unwrap();
    let offsets = PointOffsets::upload(device, &[0, 1]).unwrap();
    let view = IndexView::upload(device, &[0, 1], &[0], 1).unwrap();
    let points = device.upload(&round(&point)).unwrap();
    let local_len = kind.local_planes() * n * count;
    let mut locals = device.upload(&vec![zero; local_len]).unwrap();
    let (_, level) = half_level(kind);
    let inputs = HelmholtzP2lInputs {
        view: &view,
        box_level: 1,
        first_box: 0,
        boxes: &boxes,
        leaves: &leaves,
        source_offsets: &offsets,
        sources: points.as_slice(),
        source_kind: SourceKind::Charges,
        kind,
        level,
        degree: p,
        stride_degree: p,
    };
    helmholtz_p2l(device, layout, &inputs, locals.as_slice_mut()).unwrap();
    let mut local = vec![zero; local_len];
    device.download(locals.as_slice(), &mut local).unwrap();
    // A multipole of fixed values, decaying with the degree.
    let values: Vec<f64> = (0..kind.multipole_planes() * n * count)
        .map(|i| (1.0 + (i % 5) as f64) / (1.0 + (i % n) as f64).powi(2))
        .collect();
    let multipoles = device.upload(&round(&values)).unwrap();
    let input = device.upload(&round(&[0.1, 0.2, 0.3])).unwrap();
    let mut output = device.upload(&vec![zero; kind.output_columns()]).unwrap();
    let inputs = HelmholtzM2pInputs {
        view: &view,
        box_level: 1,
        first_leaf: 0,
        boxes: &boxes,
        leaves: &leaves,
        target_offsets: &offsets,
        target_input: input.as_slice(),
        kind,
        level,
        degree: p,
        stride_degree: p,
    };
    helmholtz_m2p(
        device,
        layout,
        false,
        &inputs,
        multipoles.as_slice(),
        output.as_slice_mut(),
    )
    .unwrap();
    let mut potential = vec![zero; kind.output_columns()];
    device.download(output.as_slice(), &mut potential).unwrap();
    let widen = |values: Vec<T>| values.into_iter().map(DeviceFloat::widen).collect();
    (widen(local), widen(potential))
}

tests_on!(
    cuda: p2l_against_the_reference,
    m2p_against_the_reference,
    far_large_degrees,
    far_identities,
    far_empty_and_refusals,
);
