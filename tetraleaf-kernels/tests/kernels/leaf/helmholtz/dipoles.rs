//! The dipole terms of the device P2M and P2L of the Helmholtz family (Helmholtz CH7.3c) on the
//! cube layout, in f64: dipoles alone and with charges, on the complex path (real and complex
//! moments, real and complex k̂, P2M's multipoles of 1 and 2 planes) and Yukawa's real path (one
//! and two columns), P2M in the box's own frame (its leaf's points at the centre, the corners, the
//! z-axis and random), P2L at the exact frames of X lists formed from integer coordinates (target
//! boxes on levels 2, 9 and 16, the entries spread over every direction).
//!
//! Error measures (the contract of docs/helmholtz/tasks/CH7.3c.md, C = 10), against
//! `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their `_yukawa` forms in f64
//! (with charges: the charge operator, then the dipole operator, into the same expansion), in the
//! units the host's operator uses (P2M the box's; P2L the X leaf's, the charges and moments times
//! r̂(t|s)), from zero outputs, per coefficient (the modulus over both planes, or the real
//! difference), with wₙ = √((2n + 1)/(4π)), N the points of the row, xⱼ = k̂ρⱼ, Dⱼ the sum of the
//! moment's component moduli and tₙⱼ = |fₙ(xⱼ)|/ρⱼ (|k̂|/(3s) for n = 1 at ρ = 0):
//! - **dipoles**: C u wₙ Σⱼ F Dⱼ eⱼ (|k̂| (((n + 1)² + N + 2) |fₙ′| + |xⱼ| |fₙ| + |xⱼ| |fₙ′|) +
//!   ((n + 1)³ + n(n + 1) + N + |xⱼ|) tₙⱼ), P2M with fₙ = ĵₙ (îₙ), F = 1 and eⱼ = e^{Im(k̂)ρⱼ − β},
//!   P2L with fₙ = ĥₙ (k̂ₙ), F = |4π k̂| and eⱼ = e^{β − Im(k̂)ρⱼ};
//! - **charges** (with `ChargesAndDipoles`, added): CH7.3a's P2M and CH7.3b's P2L contracts;
//! - **bits**: the order (charges and dipoles in one launch equal, entry position by entry
//!   position, the charges' launch and then the moments'), Yukawa's columns each the one-column
//!   launch, splits, repeats, the stride, the layouts, adding into initial values within
//!   2 (N + 1) u (|initial| + |from zero|) per value (N the terms added);
//! - the refusals (a cube of no units, p = 511, a tile beyond the shared memory) and panics
//!   (dipoles with three vectors, a short store).
//!
//! Every test prints the device and its worst ratios to the contracts.

use std::f64::consts::PI;

use tetraleaf_kernels::helmholtz_leaf::{
    HelmholtzLeafKind, HelmholtzP2lInputs, HelmholtzP2mInputs, default_layout_for, helmholtz_p2l,
    helmholtz_p2m,
};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::view::{BoxCoordinates, IndexView, LeafCoordinates, PointOffsets};
use tetraleaf_kernels::{Device, DeviceFloat, KernelError, SourceKind};
use tetraleaf_math::radial::{bessel_j, hankel_h, modified_i, modified_k};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace};

use super::far::{Key, box_levels, frame_of, half_level, targets_on, x_list};
use super::{C, Cx, U, expansions, kernel_level, level_of, paths, points, reference, uniform};
use crate::common::{SplitMix64, assert_bits, assert_same, tests_on};

/// The operator of a case.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    /// P2M: row t box t, its entry its own leaf, the box's frame.
    P2m,
    /// P2L: rows the boxes `1..` of `level`, their X-list leaves.
    P2l { level: u32 },
}

/// A source leaf: its key (P2L's frames), its points, its w charges and its 3w moment values per
/// point (point j, component a, column v at 3w j + w a + v).
struct Leaf {
    key: Key,
    points: Vec<[f64; 3]>,
    charges: Vec<f64>,
    moments: Vec<f64>,
}

/// One level's P2M or P2L call with charges and moments at every point.
struct Case {
    op: Op,
    kind: HelmholtzLeafKind,
    p: usize,
    q: usize,
    /// P2L's boxes of the level (box 0 first, then the rows').
    boxes: Vec<[u32; 3]>,
    leaves: Vec<Leaf>,
    /// Row r: its entries.
    rows: Vec<Vec<u32>>,
}

impl Case {
    fn leaf(rng: &mut SplitMix64, kind: HelmholtzLeafKind, key: Key, n: usize) -> Leaf {
        let w = kind.charge_columns();
        Leaf {
            key,
            points: points(rng, n),
            charges: (0..n * w).map(|_| uniform(rng)).collect(),
            moments: (0..3 * n * w).map(|_| uniform(rng)).collect(),
        }
    }

    /// P2M: a box per leaf of `counts` points, and a box without a leaf after the first.
    fn p2m(
        rng: &mut SplitMix64,
        kind: HelmholtzLeafKind,
        p: usize,
        q: usize,
        counts: &[usize],
    ) -> Self {
        let leaves: Vec<Leaf> = counts
            .iter()
            .map(|&n| Self::leaf(rng, kind, (0, [0; 3]), n))
            .collect();
        let mut rows = Vec::new();
        for j in 0..leaves.len() {
            rows.push(vec![j as u32]);
            if j == 0 {
                rows.push(Vec::new());
            }
        }
        Self {
            op: Op::P2m,
            kind,
            p,
            q,
            boxes: Vec::new(),
            leaves,
            rows,
        }
    }

    /// P2L: CH7.3b's X lists on `level` (leaves of 9, 0, 30 and 1 points), and a row without
    /// entries.
    fn p2l(rng: &mut SplitMix64, kind: HelmholtzLeafKind, p: usize, q: usize, level: u32) -> Self {
        let mut boxes = vec![[0, 0, 0]];
        let mut leaves = Vec::new();
        let mut rows = Vec::new();
        let counts = [9, 0, 30, 1];
        for (i, t) in targets_on(level).iter().enumerate() {
            boxes.push(t.1);
            let mut row = Vec::new();
            for s in x_list(*t, 3 - i) {
                let n = counts[leaves.len() % counts.len()];
                row.push(leaves.len() as u32);
                leaves.push(Self::leaf(rng, kind, s, n));
            }
            rows.push(row);
        }
        boxes.push([0, 0, 1]);
        rows.push(Vec::new());
        Self {
            op: Op::P2l { level },
            kind,
            p,
            q,
            boxes,
            leaves,
            rows,
        }
    }

    fn stride(&self) -> usize {
        (self.q + 1) * (self.q + 1)
    }

    /// The planes per expansion of the output.
    fn planes(&self) -> usize {
        match self.op {
            Op::P2m => self.kind.multipole_planes(),
            Op::P2l { .. } => self.kind.local_planes(),
        }
    }

    fn block(&self) -> usize {
        expansions(self.kind) * self.planes() * self.stride()
    }

    fn len(&self) -> usize {
        self.rows.len() * self.block()
    }

    /// The source store of `source_kind`: per leaf its triples, its charges, its moments.
    fn store(&self, source_kind: SourceKind) -> (Vec<u32>, Vec<f64>) {
        let mut offsets = vec![0u32];
        let mut sources = Vec::new();
        for leaf in &self.leaves {
            offsets.push(offsets.last().unwrap() + leaf.points.len() as u32);
            sources.extend(leaf.points.iter().flatten());
            if source_kind.has_charges() {
                sources.extend(&leaf.charges);
            }
            if source_kind.has_dipoles() {
                sources.extend(&leaf.moments);
            }
        }
        (offsets, sources)
    }
}

/// Runs `rows` (the case's, or another set of entries per row) of a case with the sources
/// `source_kind` from `initial`, split into launches at `splits`.
fn run(
    device: &mut Device,
    case: &Case,
    layout: LeafLayout,
    source_kind: SourceKind,
    rows: &[Vec<u32>],
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    run_store(
        device,
        case,
        layout,
        (source_kind, source_kind),
        rows,
        initial,
        splits,
    )
}

/// As [`run`], the call's source kind and the store's (`kinds`) given apart (a short store).
fn run_store(
    device: &mut Device,
    case: &Case,
    layout: LeafLayout,
    (source_kind, store_kind): (SourceKind, SourceKind),
    rows: &[Vec<u32>],
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    let (offsets, sources) = case.store(store_kind);
    let source_offsets = PointOffsets::upload(device, &offsets)?;
    let sources = device.upload(&sources)?;
    let mut out = device.upload(initial)?;
    let block = case.block();
    let mut bounds = vec![0];
    bounds.extend_from_slice(splits);
    bounds.push(rows.len());
    let frames = match case.op {
        Op::P2m => None,
        Op::P2l { level } => {
            let keys: Vec<Key> = case.leaves.iter().map(|l| l.key).collect();
            Some((
                level,
                BoxCoordinates::upload(device, &box_levels(level, &case.boxes))?,
                LeafCoordinates::upload(device, &keys)?,
            ))
        }
    };
    for pair in bounds.windows(2) {
        let part = &rows[pair[0]..pair[1]];
        let row_offsets: Vec<u32> = std::iter::once(0)
            .chain(part.iter().scan(0u32, |t, r| {
                *t += r.len() as u32;
                Some(*t)
            }))
            .collect();
        let entries: Vec<u32> = part.iter().flatten().copied().collect();
        let view = IndexView::upload(device, &row_offsets, &entries, case.leaves.len())?;
        let slice = out.slice_mut(pair[0] * block..pair[1] * block);
        match &frames {
            None => {
                let inputs = HelmholtzP2mInputs {
                    view: &view,
                    source_offsets: &source_offsets,
                    sources: sources.as_slice(),
                    source_kind,
                    kind: case.kind,
                    level: kernel_level(case.kind),
                    degree: case.p,
                    stride_degree: case.q,
                };
                helmholtz_p2m(device, layout, &inputs, slice)?;
            }
            Some((level, boxes, leaves)) => {
                let inputs = HelmholtzP2lInputs {
                    view: &view,
                    box_level: *level as usize,
                    first_box: 1 + pair[0],
                    boxes,
                    leaves,
                    source_offsets: &source_offsets,
                    sources: sources.as_slice(),
                    source_kind,
                    kind: case.kind,
                    level: half_level(case.kind).1,
                    degree: case.p,
                    stride_degree: case.q,
                };
                helmholtz_p2l(device, layout, &inputs, slice)?;
            }
        }
    }
    let mut host = vec![0.0; initial.len()];
    device.download(out.as_slice(), &mut host)?;
    Ok(host)
}

/// The radial magnitudes of one point: |fₙ|, |fₙ′| (n ≤ p), |x| and e.
struct Radial {
    f: Vec<f64>,
    df: Vec<f64>,
    x: f64,
    e: f64,
}

/// The radial functions of the case's operator and path at ρ, magnitudes only.
fn radial(case: &Case, level: &Level<f64>, rho: f64) -> Radial {
    let p = case.p;
    let (k, s, beta) = (level.k(), level.scale(), level.damping());
    let mut c = vec![Cx::new(0.0, 0.0); p + 1];
    let mut dc = vec![Cx::new(0.0, 0.0); p + 1];
    let mut r = vec![0.0; p + 1];
    let mut dr = vec![0.0; p + 1];
    let yukawa = matches!(case.kind, HelmholtzLeafKind::Yukawa { .. });
    match (case.op, yukawa) {
        (Op::P2m, false) => bessel_j(k * rho, s, &mut c, Some(&mut dc)),
        (Op::P2m, true) => modified_i(k.im * rho, s, &mut r, Some(&mut dr)),
        (Op::P2l { .. }, false) => hankel_h(k * rho, s, &mut c, Some(&mut dc)),
        (Op::P2l { .. }, true) => modified_k(k.im * rho, s, &mut r, Some(&mut dr)),
    }
    let (f, df) = if yukawa {
        (
            r.iter().map(|v| v.abs()).collect(),
            dr.iter().map(|v| v.abs()).collect(),
        )
    } else {
        (
            c.iter().map(|v| v.norm()).collect(),
            dc.iter().map(|v| v.norm()).collect(),
        )
    };
    let e = match case.op {
        Op::P2m => (k.im * rho - beta).exp(),
        Op::P2l { .. } => (beta - k.im * rho).exp(),
    };
    Radial {
        f,
        df,
        x: k.norm() * rho,
        e,
    }
}

/// The reference's output of a case with `source_kind` from zero, and the contract per value.
fn reference_output(case: &Case, source_kind: SourceKind) -> (Vec<f64>, Vec<f64>) {
    let (p, stride, block) = (case.p, case.stride(), case.block());
    let len = (p + 1) * (p + 1);
    let w = case.kind.charge_columns();
    let planes = case.planes();
    let yukawa = matches!(case.kind, HelmholtzLeafKind::Yukawa { .. });
    let complex_charges = matches!(case.kind, HelmholtzLeafKind::Complex { charges: 2, .. });
    let mut ws = Workspace::new(p);
    let mut out = vec![0.0; case.len()];
    let mut bound = vec![0.0; case.len()];
    for (r, row) in case.rows.iter().enumerate() {
        let n_all: usize = row
            .iter()
            .map(|&j| case.leaves[j as usize].points.len())
            .sum();
        for v in 0..expansions(case.kind) {
            let first = r * block + v * planes * stride;
            let mut e = vec![0.0; if yukawa { len } else { 2 * len }];
            let mut magnitude = vec![0.0; p + 1];
            for &j in row {
                let leaf = &case.leaves[j as usize];
                let (level, frame) = match case.op {
                    Op::P2m => (level_of(case.kind), Frame::new([0.0; 3], 1.0)),
                    Op::P2l { level } => {
                        let (c, ratio) = frame_of((level, case.boxes[1 + r]), leaf.key);
                        (half_level(case.kind).0, Frame::new(c, ratio))
                    }
                };
                // The charges and moments in the box's units (P2L: times r̂(t|s), exact).
                let scale = match case.op {
                    Op::P2m => 1.0,
                    Op::P2l { .. } => frame.radius,
                };
                let n = leaf.points.len();
                let column = if yukawa { v } else { 0 };
                let charge = |i: usize| {
                    let a = leaf.charges[i * w + column] * scale;
                    let b = if complex_charges {
                        leaf.charges[i * w + 1] * scale
                    } else {
                        0.0
                    };
                    Cx::new(a, b)
                };
                let moment = |i: usize| -> [Cx; 3] {
                    std::array::from_fn(|a| {
                        let at = 3 * w * i + w * a + column;
                        let re = leaf.moments[at] * scale;
                        let im = if complex_charges {
                            leaf.moments[at + 1] * scale
                        } else {
                            0.0
                        };
                        Cx::new(re, im)
                    })
                };
                let pts = &leaf.points;
                let q: Vec<Cx> = (0..n).map(charge).collect();
                let d: Vec<[Cx; 3]> = (0..n).map(moment).collect();
                let qr: Vec<f64> = q.iter().map(|c| c.re).collect();
                let dr: Vec<[f64; 3]> = d.iter().map(|m| m.map(|c| c.re)).collect();
                match (case.op, yukawa) {
                    (Op::P2m, false) => {
                        if source_kind.has_charges() {
                            reference::p2m(p, &level, &frame, pts, &q, &mut ws, &mut e);
                        }
                        if source_kind.has_dipoles() {
                            reference::p2m_dipoles(p, &level, &frame, pts, &d, &mut ws, &mut e);
                        }
                    }
                    (Op::P2m, true) => {
                        if source_kind.has_charges() {
                            reference::p2m_yukawa(p, &level, &frame, pts, &qr, &mut ws, &mut e);
                        }
                        if source_kind.has_dipoles() {
                            let m = &mut e;
                            reference::p2m_dipoles_yukawa(p, &level, &frame, pts, &dr, &mut ws, m);
                        }
                    }
                    (Op::P2l { .. }, false) => {
                        if source_kind.has_charges() {
                            reference::p2l(p, &level, &frame, pts, &q, &mut ws, &mut e);
                        }
                        if source_kind.has_dipoles() {
                            reference::p2l_dipoles(p, &level, &frame, pts, &d, &mut ws, &mut e);
                        }
                    }
                    (Op::P2l { .. }, true) => {
                        if source_kind.has_charges() {
                            reference::p2l_yukawa(p, &level, &frame, pts, &qr, &mut ws, &mut e);
                        }
                        if source_kind.has_dipoles() {
                            let m = &mut e;
                            reference::p2l_dipoles_yukawa(p, &level, &frame, pts, &dr, &mut ws, m);
                        }
                    }
                }
                // The contracts' sums.
                let k = level.k().norm();
                let factor = match case.op {
                    Op::P2m => 1.0,
                    Op::P2l { .. } => 4.0 * PI * k,
                };
                let n_all = n_all as f64;
                for (i, y) in pts.iter().enumerate() {
                    let rho: [f64; 3] = std::array::from_fn(|a| y[a] - frame.centre[a]);
                    let rr = rho[0].hypot(rho[1]).hypot(rho[2]);
                    let rad = radial(case, &level, rr);
                    let size_q = if yukawa { qr[i].abs() } else { q[i].norm() };
                    let size_d: f64 = if yukawa {
                        dr[i].iter().map(|c| c.abs()).sum()
                    } else {
                        d[i].iter().map(|c| c.norm()).sum()
                    };
                    for (nn, size) in magnitude.iter_mut().enumerate() {
                        let n1 = (nn + 1) as f64;
                        let (f, df, x) = (rad.f[nn], rad.df[nn], rad.x);
                        if source_kind.has_charges() {
                            // CH7.3a's P2M (complex: no |x| |ĵₙ| term) and CH7.3b's P2L.
                            let extra = if case.op == Op::P2m && !yukawa {
                                0.0
                            } else {
                                f
                            };
                            *size += factor
                                * size_q
                                * rad.e
                                * ((n1 * n1 + n_all) * f + x * (df + extra));
                        }
                        if source_kind.has_dipoles() {
                            let t = if rr > 0.0 {
                                f / rr
                            } else if nn == 1 {
                                k / (3.0 * level.scale())
                            } else {
                                0.0
                            };
                            let nf = nn as f64;
                            *size += factor
                                * size_d
                                * rad.e
                                * (k * ((n1 * n1 + n_all + 2.0) * df + x * f + x * df)
                                    + (n1 * n1 * n1 + nf * (nf + 1.0) + n_all + x) * t);
                        }
                    }
                }
            }
            for a in 0..planes {
                out[first + a * stride..first + a * stride + len]
                    .copy_from_slice(&e[a * len..(a + 1) * len]);
            }
            if planes == 1 && !yukawa {
                assert!(
                    e[len..].iter().all(|&x| x == 0.0),
                    "a real multipole's imaginary plane"
                );
            }
            for (nn, size) in magnitude.iter().enumerate() {
                let w_n = ((2 * nn + 1) as f64 / (4.0 * PI)).sqrt();
                for i in nn * nn..(nn + 1) * (nn + 1) {
                    bound[first + i] = C * U * w_n * size + f64::MIN_POSITIVE;
                }
            }
        }
    }
    (out, bound)
}

/// The worst ratio (to the contract, times C) of a case with `source_kind` on `layout`, from zero
/// outputs; panics on a breach or a slot beyond the first degrees that moved.
fn check(device: &mut Device, case: &Case, layout: LeafLayout, source_kind: SourceKind) -> f64 {
    let initial = vec![0.0; case.len()];
    let got = run(device, case, layout, source_kind, &case.rows, &initial, &[]).unwrap();
    let (want, bound) = reference_output(case, source_kind);
    let (p, stride, block) = (case.p, case.stride(), case.block());
    let planes = case.planes();
    let len = (p + 1) * (p + 1);
    let mut worst: f64 = 0.0;
    for r in 0..case.rows.len() {
        for v in 0..expansions(case.kind) {
            let first = r * block + v * planes * stride;
            for i in 0..stride {
                let at = first + i;
                if i >= len {
                    for a in 0..planes {
                        assert_eq!(
                            got[at + a * stride].to_bits(),
                            0,
                            "{:?}: slot {i} beyond the first degrees moved",
                            case.op
                        );
                    }
                    continue;
                }
                let d = if planes == 2 {
                    Cx::new(got[at] - want[at], got[at + stride] - want[at + stride]).norm()
                } else {
                    (got[at] - want[at]).abs()
                };
                assert!(
                    got[at].is_finite() && d <= bound[at],
                    "{:?} {source_kind} {:?} p = {p}: row {r} vector {v} slot {i}: {} against {}, \
                     bound {:e}",
                    case.op,
                    case.kind,
                    got[at],
                    want[at],
                    bound[at]
                );
                worst = worst.max(d / bound[at] * C);
            }
        }
    }
    worst
}

/// The layouts the tests run with `source_kind`: the default, and on CUDA also 7 units with a
/// tile of 3 and one unit with a tile of one (`cubes` chose the CPU runtime's small cases until
/// Helmholtz CHA.19).
fn layouts(device: &Device, p: usize, source_kind: SourceKind, _cubes: bool) -> Vec<LeafLayout> {
    let default = default_layout_for(device.info(), p, source_kind);
    vec![
        default,
        LeafLayout::Cube { units: 7, tile: 3 },
        LeafLayout::Cube { units: 1, tile: 1 },
    ]
}

const KINDS: [SourceKind; 2] = [SourceKind::Dipoles, SourceKind::ChargesAndDipoles];

/// The paths of the reference tests: CH7.3a's, and Yukawa's two columns.
fn dipole_paths() -> Vec<HelmholtzLeafKind> {
    let mut out = paths(1);
    out.push(HelmholtzLeafKind::Yukawa {
        kappa: 30.0,
        columns: 2,
    });
    out
}

/// Dipole P2M against the reference on every path, degree and layout, alone and with charges.
fn dipole_p2m_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7321);
    let mut worst = [0.0f64; 2];
    for p in [0, 1, 8, 20, 30, 45, 62] {
        for kind in dipole_paths() {
            let case = Case::p2m(&mut rng, kind, p, p, &[1, 0, 9, 17]);
            for (s, &source_kind) in KINDS.iter().enumerate() {
                for layout in layouts(device, p, source_kind, false) {
                    worst[s] = worst[s].max(check(device, &case, layout, source_kind));
                }
            }
        }
    }
    println!(
        "dipole p2m: worst {:.3} (dipoles), {:.3} (charges and dipoles) of the contract's C = {C}",
        worst[0], worst[1]
    );
}

/// Dipole P2L against the reference on every path, degree, level and layout.
fn dipole_p2l_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7322);
    let mut worst = [0.0f64; 2];
    for level in [2, 9, 16] {
        for p in [0, 1, 8, 20, 30, 45, 62] {
            for kind in dipole_paths() {
                if kind.multipole_planes() == 1 {
                    continue;
                }
                let case = Case::p2l(&mut rng, kind, p, p, level);
                for (s, &source_kind) in KINDS.iter().enumerate() {
                    for layout in layouts(device, p, source_kind, false) {
                        worst[s] = worst[s].max(check(device, &case, layout, source_kind));
                    }
                }
            }
        }
    }
    println!(
        "dipole p2l: worst {:.3} (dipoles), {:.3} (charges and dipoles) of the contract's C = {C}",
        worst[0], worst[1]
    );
}

/// The large degrees: p = 120, 245 and 300 at k̂ = 62, 125 and 150 in the points' units.
fn dipole_large_degrees(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7323);
    // [operator][source kind]: P2M, P2L; dipoles, charges and dipoles.
    let mut worst = [[0.0f64; 2]; 2];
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
            for (s, &source_kind) in KINDS.iter().enumerate() {
                let layout = default_layout_for(device.info(), p, source_kind);
                let case = Case::p2m(&mut rng, kind, p, p, &[9, 17]);
                worst[0][s] = worst[0][s].max(check(device, &case, layout, source_kind));
                let case = Case::p2l(&mut rng, kind, p, p, 9);
                worst[1][s] = worst[1][s].max(check(device, &case, layout, source_kind));
            }
        }
    }
    println!(
        "dipole large degrees: p2m worst {:.3e} (dipoles), {:.3e} (charges and dipoles); p2l \
         worst {:.3e} (dipoles), {:.3e} (charges and dipoles) of C = {C}",
        worst[0][0], worst[0][1], worst[1][0], worst[1][1]
    );
}

/// The order, Yukawa's columns, splits, repeats, the stride, the layouts and adding, bit for bit.
fn dipole_identities(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7324);
    let p = 10;
    let both = SourceKind::ChargesAndDipoles;
    let layout = default_layout_for(device.info(), p, both);
    for kind in [
        HelmholtzLeafKind::Complex {
            k: [2.0, 0.5],
            charges: 2,
            vectors: 1,
            multipole_planes: 2,
        },
        HelmholtzLeafKind::Complex {
            k: [3.0, 0.0],
            charges: 1,
            vectors: 1,
            multipole_planes: 1,
        },
        HelmholtzLeafKind::Yukawa {
            kappa: 4.0,
            columns: 2,
        },
    ] {
        let mut cases = vec![Case::p2m(&mut rng, kind, p, p, &[1, 0, 9, 70])];
        if kind.multipole_planes() == 2 || matches!(kind, HelmholtzLeafKind::Yukawa { .. }) {
            cases.push(Case::p2l(&mut rng, kind, p, p, 9));
        }
        for case in &cases {
            let what = format!("{:?} {kind:?}", case.op);
            let initial: Vec<f64> = (0..case.len()).map(|_| uniform(&mut rng)).collect();
            let whole = run(device, case, layout, both, &case.rows, &initial, &[]).unwrap();
            // The order: entry position by entry position, the charges' launch, then the
            // moments' (the host's order per entry).
            let most = case.rows.iter().map(Vec::len).max().unwrap_or(0);
            let mut sequence = initial.clone();
            for k in 0..most {
                let kth: Vec<Vec<u32>> = case
                    .rows
                    .iter()
                    .map(|r| r.get(k).copied().into_iter().collect())
                    .collect();
                for source_kind in [SourceKind::Charges, SourceKind::Dipoles] {
                    sequence =
                        run(device, case, layout, source_kind, &kth, &sequence, &[]).unwrap();
                }
            }
            assert_same(
                &format!("{what}: charges and dipoles against their launches per entry"),
                &whole,
                &sequence,
            );
            // Repeats and splits.
            let again = run(device, case, layout, both, &case.rows, &initial, &[]).unwrap();
            assert_bits(&format!("{what}: repeated launches"), &again, &whole);
            let rows: Vec<usize> = (1..case.rows.len()).collect();
            let split = run(device, case, layout, both, &case.rows, &initial, &rows).unwrap();
            assert_bits(&format!("{what}: split at every row"), &split, &whole);
            // Adding: from zero plus the initial values, within 2 (N + 1) u per value.
            let zero = vec![0.0; case.len()];
            let from_zero = run(device, case, layout, both, &case.rows, &zero, &[]).unwrap();
            let terms = 2
                * case
                    .leaves
                    .iter()
                    .map(|l| l.points.len())
                    .max()
                    .unwrap_or(0)
                * case.rows.iter().map(Vec::len).max().unwrap_or(0);
            for ((g, a), b) in whole.iter().zip(&initial).zip(&from_zero) {
                let bound = 2.0 * (terms + 1) as f64 * U * (a.abs() + b.abs());
                assert!(
                    (g - (a + b)).abs() <= bound,
                    "{what}: adding: {g} against {} + {}",
                    a,
                    b
                );
            }
            // The layouts.
            for other in layouts(device, p, both, true) {
                let got = run(device, case, other, both, &case.rows, &initial, &[]).unwrap();
                assert_same(&format!("{what}: {other:?}"), &got, &whole);
            }
            // The stride: q = p + 3, the first degrees the stride-p launch's, the rest untouched.
            let wide = Case {
                op: case.op,
                kind: case.kind,
                p,
                q: p + 3,
                boxes: case.boxes.clone(),
                leaves: case
                    .leaves
                    .iter()
                    .map(|l| Leaf {
                        key: l.key,
                        points: l.points.clone(),
                        charges: l.charges.clone(),
                        moments: l.moments.clone(),
                    })
                    .collect(),
                rows: case.rows.clone(),
            };
            let marks: Vec<f64> = (0..wide.len()).map(|_| uniform(&mut rng)).collect();
            let mut start = marks.clone();
            let (len, sp, sq) = ((p + 1) * (p + 1), case.stride(), wide.stride());
            let planes_all = case.len() / sp;
            for plane in 0..planes_all {
                start[plane * sq..plane * sq + len]
                    .copy_from_slice(&initial[plane * sp..plane * sp + len]);
            }
            let got = run(device, &wide, layout, both, &wide.rows, &start, &[]).unwrap();
            for plane in 0..planes_all {
                assert_bits(
                    &format!("{what}: the stride's first degrees"),
                    &got[plane * sq..plane * sq + len],
                    &whole[plane * sp..plane * sp + len],
                );
                assert_bits(
                    &format!("{what}: the stride's other degrees"),
                    &got[plane * sq + len..(plane + 1) * sq],
                    &marks[plane * sq + len..(plane + 1) * sq],
                );
            }
            // Yukawa's columns: each the one-column launch on its column.
            if let HelmholtzLeafKind::Yukawa { kappa, columns } = case.kind {
                let one = HelmholtzLeafKind::Yukawa { kappa, columns: 1 };
                for v in 0..columns {
                    let single = Case {
                        op: case.op,
                        kind: one,
                        p,
                        q: p,
                        boxes: case.boxes.clone(),
                        leaves: case
                            .leaves
                            .iter()
                            .map(|l| Leaf {
                                key: l.key,
                                points: l.points.clone(),
                                charges: l
                                    .charges
                                    .iter()
                                    .skip(v)
                                    .step_by(columns)
                                    .copied()
                                    .collect(),
                                moments: l
                                    .moments
                                    .iter()
                                    .skip(v)
                                    .step_by(columns)
                                    .copied()
                                    .collect(),
                            })
                            .collect(),
                        rows: case.rows.clone(),
                    };
                    let sp1 = single.stride();
                    let start: Vec<f64> = (0..case.rows.len())
                        .flat_map(|r| {
                            let at = r * case.block() + v * sp1;
                            initial[at..at + sp1].to_vec()
                        })
                        .collect();
                    let got =
                        run(device, &single, layout, both, &single.rows, &start, &[]).unwrap();
                    for r in 0..case.rows.len() {
                        let at = r * case.block() + v * sp1;
                        assert_bits(
                            &format!("{what}: column {v}"),
                            &got[r * sp1..(r + 1) * sp1],
                            &whole[at..at + sp1],
                        );
                    }
                }
            }
        }
    }
    println!("dipole identities: held, bit for bit");
}

/// Asserts that `caught` is a panic whose message contains `expected`.
fn assert_panics<R>(caught: std::thread::Result<R>, expected: &str, what: &str) {
    let Err(payload) = caught else {
        panic!("{what}: no panic");
    };
    let message = payload
        .downcast_ref::<String>()
        .map(String::as_str)
        .or_else(|| payload.downcast_ref::<&str>().copied())
        .unwrap_or("");
    assert!(
        message.contains(expected),
        "{what}: the panic {message:?} does not say {expected:?}"
    );
}

/// Empty calls launch nothing; the refusals and panics.
fn dipole_empty_and_refusals(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7325);
    let p = 4;
    let both = SourceKind::ChargesAndDipoles;
    let kind = HelmholtzLeafKind::Complex {
        k: [1.0, 0.0],
        charges: 2,
        vectors: 1,
        multipole_planes: 2,
    };
    let layout = default_layout_for(device.info(), p, both);
    for mut case in [
        Case::p2m(&mut rng, kind, p, p, &[3, 2]),
        Case::p2l(&mut rng, kind, p, p, 9),
    ] {
        let what = format!("{:?}", case.op);
        // An empty call.
        let empty: Vec<Vec<u32>> = vec![Vec::new(); case.rows.len()];
        let initial: Vec<f64> = (0..case.len()).map(|_| uniform(&mut rng)).collect();
        let launches = device.counters().launches;
        let got = run(device, &case, layout, both, &empty, &initial, &[]).unwrap();
        assert_eq!(
            device.counters().launches,
            launches,
            "{what}: an empty call launches"
        );
        assert_bits(&format!("{what}: an empty call"), &got, &initial);
        // A cube of no units and p = 511.
        let refused = run(
            device,
            &case,
            LeafLayout::Cube { units: 0, tile: 0 },
            both,
            &case.rows,
            &initial,
            &[],
        );
        assert!(
            matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
            "{what}: a cube of no units: {refused:?}"
        );
        // The largest tile of charges at capacity 512 (p = 300), where it holds too many dipoles:
        // refused with dipoles, run with charges.
        let info = device.info().clone();
        let per = |values: usize| values * size_of::<f64>();
        let tile =
            (info.max_shared_memory / per(5 * 512 + 1)).min(info.max_units_per_cube as usize);
        if tile >= 1 && tile * per(7 * 512 + 5) > info.max_shared_memory {
            let tile = tile as u32;
            let big = LeafLayout::Cube { units: tile, tile };
            let wide = match case.op {
                Op::P2m => Case::p2m(&mut rng, kind, 300, 300, &[1]),
                Op::P2l { level } => Case::p2l(&mut rng, kind, 300, 300, level),
            };
            let w_init = vec![0.0; wide.len()];
            let refused = run(device, &wide, big, both, &wide.rows, &w_init, &[]);
            assert!(
                matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
                "{what}: a tile of {tile} with dipoles at capacity 512: {refused:?}"
            );
            let charges = SourceKind::Charges;
            let ran = run(device, &wide, big, charges, &wide.rows, &w_init, &[]);
            assert!(
                ran.is_ok(),
                "{what}: a tile of {tile} with charges at capacity 512: {ran:?}"
            );
            println!(
                "{what}: a tile of {tile} at capacity 512 refused with dipoles, run with charges"
            );
        } else {
            println!(
                "{what}: no tile at capacity 512 fits charges and not dipoles ({} B of shared \
                 memory, {} units): not checked on this device",
                info.max_shared_memory, info.max_units_per_cube
            );
        }
        case.p = 511;
        case.q = 511;
        let high = vec![0.0; case.len()];
        let refused = run(device, &case, layout, both, &case.rows, &high, &[]);
        assert!(
            matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
            "{what}: degree 511: {refused:?}"
        );
        case.p = p;
        case.q = p;
        // A store of charges read as one with dipoles: too short.
        let initial = vec![0.0; case.len()];
        let kinds = (both, SourceKind::Charges);
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            run_store(device, &case, layout, kinds, &case.rows, &initial, &[])
        }));
        assert_panics(
            caught,
            "the source store holds",
            &format!("{what}: a short store"),
        );
    }
    // Dipoles with three vectors panic, P2M and P2L.
    let three = HelmholtzLeafKind::Complex {
        k: [1.0, 0.0],
        charges: 1,
        vectors: 3,
        multipole_planes: 2,
    };
    for case in [
        Case::p2m(&mut rng, three, p, p, &[3]),
        Case::p2l(&mut rng, three, p, p, 9),
    ] {
        let initial = vec![0.0; case.len()];
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            run(device, &case, layout, both, &case.rows, &initial, &[])
        }));
        assert_panics(
            caught,
            "dipoles carry one set of strengths",
            &format!("{:?}: dipoles with three vectors", case.op),
        );
    }
    // f32 (Helmholtz CH7.7, refused before it): the dipoles' P2M and P2L of one point run in f32
    // and agree with f64's within C (p + 1) u of f32 relative to the largest value (C = 10).
    let wide = small_dipoles::<f64>(device, layout, kind, both, p);
    let narrow = small_dipoles::<f32>(device, layout, kind, both, p);
    let bound = 10.0 * (p + 1) as f64 * f64::from(f32::EPSILON);
    for (what, (a, b)) in ["p2m", "p2l"]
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
            "{what} with dipoles: f32 {worst:e} from f64 of {scale:e}"
        );
        println!(
            "  {what} with dipoles in f32: {:.2e} of the largest value from f64's (bound {bound:.1e})",
            worst / scale
        );
    }
    println!("dipole refusals: held");
}

/// The dipoles' P2M and P2L (with `sources`) of one point at degree `p` in `T` (Helmholtz CH7.7),
/// downloaded in f64: the small calls of [`dipole_empty_and_refusals`].
fn small_dipoles<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    kind: HelmholtzLeafKind,
    sources: SourceKind,
    p: usize,
) -> (Vec<f64>, Vec<f64>) {
    let round = |values: &[f64]| values.iter().map(|&x| T::round_from(x)).collect::<Vec<T>>();
    let zero = T::round_from(0.0);
    let boxes = BoxCoordinates::upload(device, &[vec![[0, 0, 0]], vec![[0, 0, 0]]]).unwrap();
    let leaves = LeafCoordinates::upload(device, &[(0, [0, 0, 0])]).unwrap();
    let offsets = PointOffsets::upload(device, &[0, 1]).unwrap();
    let view = IndexView::upload(device, &[0, 1], &[0], 1).unwrap();
    let points = device
        .upload(&round(&[
            0.1, 0.2, 0.3, 1.0, 0.5, 0.25, -0.5, 0.5, 0.75, 0.5, -0.25,
        ]))
        .unwrap();
    let n = (p + 1) * (p + 1);
    let mut multipole = device
        .upload(&vec![zero; kind.multipole_planes() * n])
        .unwrap();
    let inputs = HelmholtzP2mInputs {
        view: &view,
        source_offsets: &offsets,
        sources: points.as_slice(),
        source_kind: sources,
        kind,
        level: kernel_level(kind),
        degree: p,
        stride_degree: p,
    };
    helmholtz_p2m(device, layout, &inputs, multipole.as_slice_mut()).unwrap();
    let mut local = device.upload(&vec![zero; kind.local_planes() * n]).unwrap();
    let inputs = HelmholtzP2lInputs {
        view: &view,
        box_level: 1,
        first_box: 0,
        boxes: &boxes,
        leaves: &leaves,
        source_offsets: &offsets,
        sources: points.as_slice(),
        source_kind: sources,
        kind,
        level: half_level(kind).1,
        degree: p,
        stride_degree: p,
    };
    helmholtz_p2l(device, layout, &inputs, local.as_slice_mut()).unwrap();
    let mut got = (
        vec![zero; kind.multipole_planes() * n],
        vec![zero; kind.local_planes() * n],
    );
    device.download(multipole.as_slice(), &mut got.0).unwrap();
    device.download(local.as_slice(), &mut got.1).unwrap();
    let widen = |values: Vec<T>| values.into_iter().map(DeviceFloat::widen).collect();
    (widen(got.0), widen(got.1))
}

tests_on!(
    cuda: dipole_p2m_against_the_reference,
    dipole_p2l_against_the_reference,
    dipole_large_degrees,
    dipole_identities,
    dipole_empty_and_refusals,
);
