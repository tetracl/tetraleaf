//! The device P2M and L2P of the Helmholtz family (Helmholtz CH7.3a) on the cube layout, in f64,
//! on the complex path (real and complex charges, real and complex k̂, one and three vectors) and
//! Yukawa's real path (one and two columns), L2P with and without gradients.
//!
//! Error measures (the contracts of `tetraleaf_tables::helmholtz::leaf`, the host batched
//! kernels', with C = 10), against `tetraleaf_ref::helmholtz::leaf::{p2m, l2p, p2m_yukawa,
//! l2p_yukawa}` in f64 on the same inputs, from the same initial values:
//! - **P2M**, per coefficient (the modulus of the complex difference over both planes; Yukawa's
//!   real difference): with N points and xⱼ = k̂ρⱼ,
//!   C u √((2n + 1)/(4π)) Σⱼ |qⱼ eⱼ| (((n + 1)² + N) |ĵₙ(xⱼ)| + |xⱼ| |ĵₙ′(xⱼ)|), and on Yukawa's
//!   path (((n + 1)² + N) îₙ + xⱼ (|îₙ′| + îₙ));
//! - **L2P**, per target and vector: the potential's modulus within
//!   C u e Σₙ wₙ Sₙ (((n + 1)² + 2n + 1) |ĵₙ| + |x| |ĵₙ′|), each gradient component within
//!   C u e Σₙ wₙ Sₙ (|k̂| (((n + 1)² + 2n + 3) |ĵₙ′| + |x| |ĵₙ|) + ((n + 1)³ + n(n + 1)) tₙ), with
//!   Yukawa's forms (the module docs of `tetraleaf_tables::helmholtz::leaf`);
//! - the contracts from zero outputs, as the host's tests; **adding**: from random initial values
//!   the output is the one from zero plus the initial values within 2 (N + 1) u (|initial| +
//!   |from zero|) per value (N the points added one by one; one add per L2P value);
//! - **bits**: vector v of an m-vector launch the one-vector launch; a call split at a row the
//!   whole call; repeated launches; at stride q > p the first degrees the stride-p launch's and
//!   the rest untouched; the potentials with gradients those without and the layouts against each
//!   other; empty rows, leaves and calls, an L2P entry below `first_box`;
//! - the refusals (f32, a cube of no units or a tile above its units, p = 511) and panics (q < p,
//!   a short store).
//!
//! Every test prints the device and its worst ratios to the contracts.

use std::f64::consts::PI;

use tetraleaf_kernels::SourceKind;
use tetraleaf_kernels::helmholtz_leaf::{
    HelmholtzL2pInputs, HelmholtzLeafKind, HelmholtzLeafLevel, HelmholtzP2mInputs, default_layout,
    helmholtz_l2p, helmholtz_p2m,
};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::view::{IndexView, PointOffsets};
use tetraleaf_kernels::{Device, DeviceFloat, KernelError};
use tetraleaf_math::Complex;
use tetraleaf_math::radial::{bessel_j, modified_i};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf as reference};

use crate::common::{SplitMix64, assert_bits, assert_same, tests_on};

mod dipoles;
mod far;

/// u of f64.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// The contracts' constant.
const C: f64 = 10.0;

type Cx = Complex<f64>;

/// The stored form's level of a path, in the level's units.
fn level_of(kind: HelmholtzLeafKind) -> Level<f64> {
    match kind {
        HelmholtzLeafKind::Complex { k, .. } => Level::new(Cx::new(k[0], k[1]), 1.0),
        HelmholtzLeafKind::Yukawa { kappa, .. } => Level::new(Cx::new(0.0, kappa), 1.0),
    }
}

/// The kernel's level of a path.
fn kernel_level(kind: HelmholtzLeafKind) -> HelmholtzLeafLevel {
    let level = level_of(kind);
    HelmholtzLeafLevel {
        scale: level.scale(),
        damping: level.damping(),
    }
}

/// Real charge columns and the m (or w) expansions of a path.
fn expansions(kind: HelmholtzLeafKind) -> usize {
    kind.output_columns() / kind.local_planes()
}

/// Points of a leaf: its corners, centre, z-axis, near the pole and random in the box.
fn points(rng: &mut SplitMix64, n: usize) -> Vec<[f64; 3]> {
    let fixed = [
        [1.0, 1.0, 1.0],
        [-1.0, -1.0, -1.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.7],
        [0.0, 0.0, -0.4],
        [1e-9, 0.0, 0.5],
        [-1.0, 1.0, -1.0],
        [0.3, -0.9, 0.0],
    ];
    let mut out: Vec<[f64; 3]> = fixed.into_iter().take(n).collect();
    while out.len() < n {
        out.push(std::array::from_fn(|_| uniform(rng)));
    }
    out
}

/// Uniform in [−1, 1).
fn uniform(rng: &mut SplitMix64) -> f64 {
    (rng.next_u64() >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

/// One level's P2M call: a box per leaf (and an empty box between), its points and charges.
struct P2mCase {
    kind: HelmholtzLeafKind,
    p: usize,
    q: usize,
    /// Per leaf its points and its w real charges per point, point-major.
    leaves: Vec<(Vec<[f64; 3]>, Vec<f64>)>,
    /// Row t: its leaf, or none.
    rows: Vec<Option<u32>>,
}

impl P2mCase {
    fn new(
        rng: &mut SplitMix64,
        kind: HelmholtzLeafKind,
        p: usize,
        q: usize,
        counts: &[usize],
    ) -> Self {
        let w = kind.charge_columns();
        let leaves: Vec<_> = counts
            .iter()
            .map(|&n| {
                let pts = points(rng, n);
                let charges = (0..n * w).map(|_| uniform(rng)).collect();
                (pts, charges)
            })
            .collect();
        // Every leaf its box, and a box without a leaf after the first.
        let mut rows: Vec<Option<u32>> = Vec::new();
        for j in 0..leaves.len() {
            rows.push(Some(j as u32));
            if j == 0 {
                rows.push(None);
            }
        }
        Self {
            kind,
            p,
            q,
            leaves,
            rows,
        }
    }

    fn stride(&self) -> usize {
        (self.q + 1) * (self.q + 1)
    }

    fn block(&self) -> usize {
        expansions(self.kind) * self.kind.multipole_planes() * self.stride()
    }
}

/// Runs a P2M case on the device from `initial`, split into launches at `splits` (row
/// boundaries), and returns the multipoles.
fn run_p2m(
    device: &mut Device,
    case: &P2mCase,
    layout: LeafLayout,
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    let mut offsets = vec![0u32];
    let mut sources = Vec::new();
    for (pts, charges) in &case.leaves {
        offsets.push(offsets.last().unwrap() + pts.len() as u32);
        sources.extend(pts.iter().flatten());
        sources.extend(charges);
    }
    let source_offsets = PointOffsets::upload(device, &offsets)?;
    let sources = device.upload(&sources)?;
    let mut out = device.upload(initial)?;
    let block = case.block();
    let mut bounds = vec![0];
    bounds.extend_from_slice(splits);
    bounds.push(case.rows.len());
    for pair in bounds.windows(2) {
        let rows = &case.rows[pair[0]..pair[1]];
        let row_offsets: Vec<u32> = std::iter::once(0)
            .chain(rows.iter().scan(0u32, |t, r| {
                *t += u32::from(r.is_some());
                Some(*t)
            }))
            .collect();
        let entries: Vec<u32> = rows.iter().flatten().copied().collect();
        let view = IndexView::upload(device, &row_offsets, &entries, case.leaves.len())?;
        let inputs = HelmholtzP2mInputs {
            view: &view,
            source_offsets: &source_offsets,
            sources: sources.as_slice(),
            source_kind: SourceKind::Charges,
            kind: case.kind,
            level: kernel_level(case.kind),
            degree: case.p,
            stride_degree: case.q,
        };
        helmholtz_p2m(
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

/// The reference's multipoles of a P2M case from `initial`, and the contract per slot.
fn reference_p2m(case: &P2mCase, initial: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (p, stride, block) = (case.p, case.stride(), case.block());
    let len = (p + 1) * (p + 1);
    let level = level_of(case.kind);
    let frame = Frame::new([0.0; 3], 1.0);
    let mut ws = Workspace::new(p);
    let w = case.kind.charge_columns();
    let planes = case.kind.multipole_planes();
    let mut out = initial.to_vec();
    let mut bound = vec![0.0; initial.len()];
    let k = level.k();
    let s = level.scale();
    for (t, row) in case.rows.iter().enumerate() {
        let Some(j) = row else { continue };
        let (pts, charges) = &case.leaves[*j as usize];
        let n_s = pts.len();
        for v in 0..expansions(case.kind) {
            let first = t * block + v * planes * stride;
            // The point weights |q e| and the radial terms per degree.
            let mut magnitude = vec![0.0; p + 1];
            let mut radial = vec![Cx::new(0.0, 0.0); p + 1];
            let mut derivative = vec![Cx::new(0.0, 0.0); p + 1];
            let mut real = vec![0.0; p + 1];
            let mut real_d = vec![0.0; p + 1];
            match case.kind {
                HelmholtzLeafKind::Complex { charges: c, .. } => {
                    let q: Vec<Cx> = (0..n_s)
                        .map(|i| {
                            let a = charges[i * w + c * v];
                            let b = if c == 2 {
                                charges[i * w + c * v + 1]
                            } else {
                                0.0
                            };
                            Cx::new(a, b)
                        })
                        .collect();
                    let mut m = vec![0.0; 2 * len];
                    for a in 0..planes {
                        m[a * len..(a + 1) * len]
                            .copy_from_slice(&out[first + a * stride..first + a * stride + len]);
                    }
                    reference::p2m(p, &level, &frame, pts, &q, &mut ws, &mut m);
                    for a in 0..planes {
                        out[first + a * stride..first + a * stride + len]
                            .copy_from_slice(&m[a * len..(a + 1) * len]);
                    }
                    if planes == 1 {
                        assert!(
                            m[len..].iter().all(|&x| x == 0.0),
                            "a real multipole's imaginary plane"
                        );
                    }
                    for (y, qj) in pts.iter().zip(&q) {
                        let r = y[0].hypot(y[1]).hypot(y[2]);
                        let x = k * r;
                        bessel_j(x, s, &mut radial, Some(&mut derivative));
                        let e = (k.im * r - level.damping()).exp();
                        for n in 0..=p {
                            let n1 = (n + 1) as f64;
                            magnitude[n] += qj.norm()
                                * e
                                * ((n1 * n1 + n_s as f64) * radial[n].norm()
                                    + x.norm() * derivative[n].norm());
                        }
                    }
                }
                HelmholtzLeafKind::Yukawa { kappa, .. } => {
                    let q: Vec<f64> = (0..n_s).map(|i| charges[i * w + v]).collect();
                    reference::p2m_yukawa(
                        p,
                        &level,
                        &frame,
                        pts,
                        &q,
                        &mut ws,
                        &mut out[first..first + len],
                    );
                    for (y, qj) in pts.iter().zip(&q) {
                        let r = y[0].hypot(y[1]).hypot(y[2]);
                        let x = kappa * r;
                        modified_i(x, s, &mut real, Some(&mut real_d));
                        let e = (x - level.damping()).exp();
                        for n in 0..=p {
                            let n1 = (n + 1) as f64;
                            magnitude[n] += qj.abs()
                                * e
                                * ((n1 * n1 + n_s as f64) * real[n].abs()
                                    + x * (real_d[n].abs() + real[n].abs()));
                        }
                    }
                }
            }
            for (n, size) in magnitude.iter().enumerate() {
                let w_n = ((2 * n + 1) as f64 / (4.0 * PI)).sqrt();
                for i in n * n..(n + 1) * (n + 1) {
                    bound[first + i] = C * U * w_n * size + f64::MIN_POSITIVE;
                }
            }
        }
    }
    (out, bound)
}

/// The worst ratio (to the contract, times C) of a P2M case on `layout`; panics on a breach or a
/// slot beyond the first degrees that moved.
fn check_p2m(device: &mut Device, case: &P2mCase, layout: LeafLayout) -> f64 {
    let initial = vec![0.0; case.rows.len() * case.block()];
    let got = run_p2m(device, case, layout, &initial, &[]).unwrap();
    let (want, bound) = reference_p2m(case, &initial);
    let (p, stride, block) = (case.p, case.stride(), case.block());
    let planes = case.kind.multipole_planes();
    let len = (p + 1) * (p + 1);
    let mut worst: f64 = 0.0;
    for t in 0..case.rows.len() {
        for v in 0..expansions(case.kind) {
            let first = t * block + v * planes * stride;
            for i in 0..stride {
                let at = first + i;
                if i >= len {
                    for a in 0..planes {
                        assert_eq!(
                            got[at + a * stride].to_bits(),
                            initial[at + a * stride].to_bits(),
                            "p2m: slot {i} beyond the first degrees moved (p = {p}, q = {})",
                            case.q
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
                    "p2m {:?} p = {p}: box {t} vector {v} slot {i}: {} against {}, bound {:e}",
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

/// One level's L2P call: target leaves, their boxes' locals and the output's initial values.
struct L2pCase {
    kind: HelmholtzLeafKind,
    p: usize,
    q: usize,
    /// Per target leaf its targets.
    targets: Vec<Vec<[f64; 3]>>,
    /// Row r (leaf `first_leaf + r`): its box, or none.
    rows: Vec<Option<u32>>,
    first_leaf: usize,
    first_box: usize,
    /// The locals of boxes `first_box..`.
    locals: Vec<f64>,
}

impl L2pCase {
    fn new(
        rng: &mut SplitMix64,
        kind: HelmholtzLeafKind,
        p: usize,
        q: usize,
        counts: &[usize],
    ) -> Self {
        let targets: Vec<_> = counts.iter().map(|&n| points(rng, n)).collect();
        // Leaf 0 is no row (first_leaf 1); the rows' boxes in reverse, one row without a box.
        let first_leaf = 1;
        let first_box = 2;
        let nrows = targets.len() - first_leaf;
        let rows: Vec<Option<u32>> = (0..nrows)
            .map(|r| (r != 1).then_some((first_box + nrows - 1 - r) as u32))
            .collect();
        let stride = (q + 1) * (q + 1);
        let block = expansions(kind) * kind.local_planes() * stride;
        let locals = (0..nrows * block).map(|_| uniform(rng)).collect();
        Self {
            kind,
            p,
            q,
            targets,
            rows,
            first_leaf,
            first_box,
            locals,
        }
    }

    fn stride(&self) -> usize {
        (self.q + 1) * (self.q + 1)
    }

    fn block(&self) -> usize {
        expansions(self.kind) * self.kind.local_planes() * self.stride()
    }

    fn per_point(&self, gradients: bool) -> usize {
        self.kind.output_columns() * if gradients { 4 } else { 1 }
    }

    fn output_len(&self, gradients: bool) -> usize {
        self.per_point(gradients) * self.targets.iter().map(Vec::len).sum::<usize>()
    }

    fn chunk(&self, leaf: usize, gradients: bool) -> usize {
        self.per_point(gradients) * self.targets[..leaf].iter().map(Vec::len).sum::<usize>()
    }
}

/// Runs an L2P case on the device from `initial`, split into launches at `splits`, and
/// returns the target output.
fn run_l2p(
    device: &mut Device,
    case: &L2pCase,
    layout: LeafLayout,
    gradients: bool,
    initial: &[f64],
    splits: &[usize],
) -> Result<Vec<f64>, KernelError> {
    let mut offsets = vec![0u32];
    let mut input = Vec::new();
    for t in &case.targets {
        offsets.push(offsets.last().unwrap() + t.len() as u32);
        input.extend(t.iter().flatten());
    }
    let target_offsets = PointOffsets::upload(device, &offsets)?;
    let input = device.upload(&input)?;
    let locals = device.upload(&case.locals)?;
    let mut out = device.upload(initial)?;
    let nboxes = case.first_box + case.locals.len() / case.block();
    let mut bounds = vec![0];
    bounds.extend_from_slice(splits);
    bounds.push(case.rows.len());
    for pair in bounds.windows(2) {
        let rows = &case.rows[pair[0]..pair[1]];
        let row_offsets: Vec<u32> = std::iter::once(0)
            .chain(rows.iter().scan(0u32, |t, r| {
                *t += u32::from(r.is_some());
                Some(*t)
            }))
            .collect();
        let entries: Vec<u32> = rows.iter().flatten().copied().collect();
        let view = IndexView::upload(device, &row_offsets, &entries, nboxes)?;
        let inputs = HelmholtzL2pInputs {
            view: &view,
            first_leaf: case.first_leaf + pair[0],
            first_box: case.first_box,
            target_offsets: &target_offsets,
            target_input: input.as_slice(),
            kind: case.kind,
            level: kernel_level(case.kind),
            degree: case.p,
            stride_degree: case.q,
        };
        helmholtz_l2p(
            device,
            layout,
            gradients,
            &inputs,
            locals.as_slice(),
            out.as_slice_mut(),
        )?;
    }
    let mut host = vec![0.0; initial.len()];
    device.download(out.as_slice(), &mut host)?;
    Ok(host)
}

/// The reference's output of an L2P case from `initial`, and the contracts per value (the
/// potential's, then each gradient component's, in the output's layout).
fn reference_l2p(case: &L2pCase, gradients: bool, initial: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let p = case.p;
    let len = (p + 1) * (p + 1);
    let level = level_of(case.kind);
    let frame = Frame::new([0.0; 3], 1.0);
    let mut ws = Workspace::new(p);
    let (k, s, beta) = (level.k(), level.scale(), level.damping());
    let o = case.kind.output_columns();
    let planes = case.kind.local_planes();
    let mut out = initial.to_vec();
    let mut bound = vec![0.0; initial.len()];
    for (r, row) in case.rows.iter().enumerate() {
        let leaf = case.first_leaf + r;
        let targets = &case.targets[leaf];
        let nt = targets.len();
        let chunk = case.chunk(leaf, gradients);
        let Some(b) = row else { continue };
        for v in 0..expansions(case.kind) {
            let first = (*b as usize - case.first_box) * case.block() + v * planes * case.stride();
            let mut local = vec![0.0; planes * len];
            for a in 0..planes {
                local[a * len..(a + 1) * len].copy_from_slice(
                    &case.locals[first + a * case.stride()..first + a * case.stride() + len],
                );
            }
            // Σₘ |L̂ₙᵐ| per degree.
            let size: Vec<f64> = (0..=p)
                .map(|n| {
                    (n * n..(n + 1) * (n + 1))
                        .map(|i| {
                            if planes == 2 {
                                Cx::new(local[i], local[len + i]).norm()
                            } else {
                                local[i].abs()
                            }
                        })
                        .sum()
                })
                .collect();
            let col = if planes == 2 { 2 * v } else { v };
            let phi_at = |i: usize, c: usize| chunk + c * nt + i;
            let grad_at = |i: usize, c: usize, a: usize| chunk + o * nt + 3 * (c * nt + i) + a;
            match case.kind {
                HelmholtzLeafKind::Complex { .. } => {
                    let mut phi: Vec<Cx> = (0..nt)
                        .map(|i| Cx::new(out[phi_at(i, col)], out[phi_at(i, col + 1)]))
                        .collect();
                    let mut grad: Vec<[Cx; 3]> = (0..nt)
                        .map(|i| {
                            if gradients {
                                std::array::from_fn(|a| {
                                    Cx::new(out[grad_at(i, col, a)], out[grad_at(i, col + 1, a)])
                                })
                            } else {
                                [Cx::new(0.0, 0.0); 3]
                            }
                        })
                        .collect();
                    reference::l2p(
                        p,
                        &level,
                        &frame,
                        &local,
                        targets,
                        &mut ws,
                        &mut phi,
                        gradients.then_some(&mut grad[..]),
                    );
                    for i in 0..nt {
                        out[phi_at(i, col)] = phi[i].re;
                        out[phi_at(i, col + 1)] = phi[i].im;
                        if gradients {
                            for a in 0..3 {
                                out[grad_at(i, col, a)] = grad[i][a].re;
                                out[grad_at(i, col + 1, a)] = grad[i][a].im;
                            }
                        }
                    }
                }
                HelmholtzLeafKind::Yukawa { .. } => {
                    let mut phi: Vec<f64> = (0..nt).map(|i| out[phi_at(i, col)]).collect();
                    let mut grad: Vec<[f64; 3]> = (0..nt)
                        .map(|i| {
                            if gradients {
                                std::array::from_fn(|a| out[grad_at(i, col, a)])
                            } else {
                                [0.0; 3]
                            }
                        })
                        .collect();
                    reference::l2p_yukawa(
                        p,
                        &level,
                        &frame,
                        &local,
                        targets,
                        &mut ws,
                        &mut phi,
                        gradients.then_some(&mut grad[..]),
                    );
                    for i in 0..nt {
                        out[phi_at(i, col)] = phi[i];
                        if gradients {
                            for a in 0..3 {
                                out[grad_at(i, col, a)] = grad[i][a];
                            }
                        }
                    }
                }
            }
            // The contracts per target.
            let mut radial = vec![Cx::new(0.0, 0.0); p + 1];
            let mut derivative = vec![Cx::new(0.0, 0.0); p + 1];
            let mut real = vec![0.0; p + 1];
            let mut real_d = vec![0.0; p + 1];
            for (i, x) in targets.iter().enumerate() {
                let r = x[0].hypot(x[1]).hypot(x[2]);
                let (mut b_phi, mut b_grad) = (0.0, 0.0);
                let e = match case.kind {
                    HelmholtzLeafKind::Complex { .. } => {
                        let z = k * r;
                        bessel_j(z, s, &mut radial, Some(&mut derivative));
                        for n in 0..=p {
                            let w = ((2 * n + 1) as f64 / (4.0 * PI)).sqrt() * size[n];
                            let (j, dj) = (radial[n].norm(), derivative[n].norm());
                            let t = tangential(r, n, j, k.norm(), s);
                            let n1 = (n + 1) as f64;
                            b_phi += w * ((n1 * n1 + (2 * n + 1) as f64) * j + z.norm() * dj);
                            b_grad += w
                                * (k.norm() * ((n1 * n1 + (2 * n + 3) as f64) * dj + z.norm() * j)
                                    + (n1 * n1 * n1 + (n * (n + 1)) as f64) * t);
                        }
                        (k.im * r - beta).exp()
                    }
                    HelmholtzLeafKind::Yukawa { kappa, .. } => {
                        let xr = kappa * r;
                        modified_i(xr, s, &mut real, Some(&mut real_d));
                        for n in 0..=p {
                            let w = ((2 * n + 1) as f64 / (4.0 * PI)).sqrt() * size[n];
                            let (iv, di) = (real[n].abs(), real_d[n].abs());
                            let t = tangential(r, n, iv, kappa, s);
                            let n1 = (n + 1) as f64;
                            b_phi += w * ((n1 * n1 + (2 * n + 1) as f64) * iv + xr * (di + iv));
                            b_grad += w
                                * (kappa
                                    * ((n1 * n1 + (2 * n + 3) as f64) * di + xr * iv + xr * di)
                                    + (n1 * n1 * n1 + (n * (n + 1)) as f64 + xr) * t);
                        }
                        (xr - beta).exp()
                    }
                };
                bound[phi_at(i, col)] = C * U * e * b_phi + f64::MIN_POSITIVE;
                if gradients {
                    for a in 0..3 {
                        bound[grad_at(i, col, a)] = C * U * e * b_grad + f64::MIN_POSITIVE;
                    }
                }
            }
        }
    }
    (out, bound)
}

/// tₙ of the contracts: |fₙ|/r, or its limit at the centre.
fn tangential(r: f64, n: usize, f: f64, k: f64, s: f64) -> f64 {
    if r > 0.0 {
        f / r
    } else if n == 1 {
        k / (3.0 * s)
    } else {
        0.0
    }
}

/// The worst ratios (to the contracts, times C) of an L2P case on `layout`, the potentials' and
/// the gradients'; panics on a breach.
fn check_l2p(
    device: &mut Device,
    case: &L2pCase,
    layout: LeafLayout,
    gradients: bool,
) -> (f64, f64) {
    let initial = vec![0.0; case.output_len(gradients)];
    let got = run_l2p(device, case, layout, gradients, &initial, &[]).unwrap();
    let (want, bound) = reference_l2p(case, gradients, &initial);
    let o = case.kind.output_columns();
    let complex = case.kind.local_planes() == 2;
    let mut worst = [0.0f64; 2];
    for (leaf, targets) in case.targets.iter().enumerate() {
        let nt = targets.len();
        let chunk = case.chunk(leaf, gradients);
        for i in 0..nt {
            for c in 0..o {
                if complex && c % 2 == 1 {
                    continue;
                }
                let mut values = vec![chunk + c * nt + i];
                if gradients {
                    values.extend((0..3).map(|a| chunk + o * nt + 3 * (c * nt + i) + a));
                }
                for (k, &at) in values.iter().enumerate() {
                    // The imaginary part's value: the next column (potential) or 3 nt on.
                    let im = if k == 0 { at + nt } else { at + 3 * nt };
                    let d = if complex {
                        Cx::new(got[at] - want[at], got[im] - want[im]).norm()
                    } else {
                        (got[at] - want[at]).abs()
                    };
                    if bound[at] == 0.0 {
                        // A target of no row: untouched.
                        assert_eq!(
                            got[at].to_bits(),
                            initial[at].to_bits(),
                            "l2p: an untouched value"
                        );
                        continue;
                    }
                    assert!(
                        got[at].is_finite() && d <= bound[at],
                        "l2p {:?} p = {}: leaf {leaf} target {i} column {c} value {k}: {} against {}, \
                         bound {:e}",
                        case.kind,
                        case.p,
                        got[at],
                        want[at],
                        bound[at]
                    );
                    let w = &mut worst[usize::from(k > 0)];
                    *w = w.max(d / bound[at] * C);
                }
            }
        }
    }
    (worst[0], worst[1])
}

/// The layouts the tests run: the default, and on CUDA also 7 units with a tile of 3 and one
/// unit with a tile of one (`cubes` chose the CPU runtime's small cases until Helmholtz CHA.19).
fn layouts(device: &Device, p: usize, _cubes: bool) -> Vec<LeafLayout> {
    vec![
        default_layout(device.info(), p),
        LeafLayout::Cube { units: 7, tile: 3 },
        LeafLayout::Cube { units: 1, tile: 1 },
    ]
}

/// The paths the tests run, at `vectors` (Yukawa: columns).
fn paths(vectors: usize) -> Vec<HelmholtzLeafKind> {
    let mut out = Vec::new();
    for k in [1e-6, 0.5, 3.0, 30.0, 100.0] {
        for (charges, planes) in [(1, 1), (1, 2), (2, 2)] {
            out.push(HelmholtzLeafKind::Complex {
                k: [k, 0.0],
                charges,
                vectors,
                multipole_planes: planes,
            });
        }
    }
    for k in [[2.0, 0.5], [10.0, 30.0], [0.3, 100.0], [0.0, 3.0]] {
        for charges in [1, 2] {
            out.push(HelmholtzLeafKind::Complex {
                k,
                charges,
                vectors,
                multipole_planes: 2,
            });
        }
    }
    for kappa in [1e-6, 1.0, 30.0, 250.0] {
        out.push(HelmholtzLeafKind::Yukawa {
            kappa,
            columns: vectors,
        });
    }
    out
}

/// P2M against the reference on every path, degree and layout.
fn p2m_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7301);
    let mut worst: f64 = 0.0;
    for p in [0, 1, 8, 20, 30, 45, 62] {
        for kind in paths(1) {
            let case = P2mCase::new(&mut rng, kind, p, p, &[1, 0, 9, 17]);
            for layout in layouts(device, p, false) {
                worst = worst.max(check_p2m(device, &case, layout));
            }
        }
    }
    println!("p2m: worst {worst:.3} of the contract's C = {C}");
}

/// L2P against the reference on every path, degree and layout, with and without gradients.
fn l2p_against_the_reference(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7302);
    let (mut worst, mut worst_phi, mut worst_g): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for p in [0, 1, 8, 20, 30, 45, 62] {
        for kind in paths(1) {
            if kind.multipole_planes() == 1 {
                continue;
            }
            let case = L2pCase::new(&mut rng, kind, p, p, &[3, 1, 0, 9, 12]);
            for layout in layouts(device, p, false) {
                worst = worst.max(check_l2p(device, &case, layout, false).0);
                let (phi, grad) = check_l2p(device, &case, layout, true);
                worst_phi = worst_phi.max(phi);
                worst_g = worst_g.max(grad);
            }
        }
    }
    println!(
        "l2p: worst {worst:.3} (potential only); with gradients {worst_phi:.3} (potential), \
         {worst_g:.3} (gradient) of C = {C}"
    );
}

/// Several vectors (and Yukawa's columns), every leaf with 70 points (several tiles).
fn several_vectors(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7303);
    for kind in [
        HelmholtzLeafKind::Complex {
            k: [3.0, 0.0],
            charges: 2,
            vectors: 3,
            multipole_planes: 2,
        },
        HelmholtzLeafKind::Complex {
            k: [3.0, 0.0],
            charges: 1,
            vectors: 3,
            multipole_planes: 1,
        },
        HelmholtzLeafKind::Complex {
            k: [2.0, 0.5],
            charges: 1,
            vectors: 3,
            multipole_planes: 2,
        },
        HelmholtzLeafKind::Yukawa {
            kappa: 2.0,
            columns: 2,
        },
    ] {
        let p = 12;
        let many = P2mCase::new(&mut rng, kind, p, p, &[70, 5]);
        let layout = default_layout(device.info(), p);
        check_p2m(device, &many, layout);
        let initial = vec![0.0; many.rows.len() * many.block()];
        let all = run_p2m(device, &many, layout, &initial, &[]).unwrap();
        let w = kind.charge_columns();
        let c = w / expansions(kind);
        for v in 0..expansions(kind) {
            // The one-vector case of vector v.
            let one_kind = match kind {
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
            let one = P2mCase {
                kind: one_kind,
                p,
                q: p,
                leaves: many
                    .leaves
                    .iter()
                    .map(|(pts, q)| {
                        let n = pts.len();
                        let column = (0..n)
                            .flat_map(|i| q[i * w + c * v..i * w + c * (v + 1)].to_vec())
                            .collect();
                        (pts.clone(), column)
                    })
                    .collect(),
                rows: many.rows.clone(),
            };
            let zeros = vec![0.0; one.rows.len() * one.block()];
            let single = run_p2m(device, &one, layout, &zeros, &[]).unwrap();
            let (b1, bm) = (one.block(), many.block());
            for t in 0..many.rows.len() {
                assert_bits(
                    "p2m: vector v of m against the one-vector launch",
                    &all[t * bm + v * b1..t * bm + (v + 1) * b1],
                    &single[t * b1..(t + 1) * b1],
                );
            }
        }
        // L2P: vector v of m against the one-vector launch.
        let case = L2pCase::new(&mut rng, kind, p, p, &[2, 40, 1, 33]);
        for gradients in [false, true] {
            let zeros = vec![0.0; case.output_len(gradients)];
            let all = run_l2p(device, &case, layout, gradients, &zeros, &[]).unwrap();
            let planes = kind.local_planes();
            let stride = case.stride();
            for v in 0..expansions(kind) {
                let one_kind = match kind {
                    HelmholtzLeafKind::Complex { k, charges, .. } => HelmholtzLeafKind::Complex {
                        k,
                        charges,
                        vectors: 1,
                        multipole_planes: 2,
                    },
                    HelmholtzLeafKind::Yukawa { kappa, .. } => {
                        HelmholtzLeafKind::Yukawa { kappa, columns: 1 }
                    }
                };
                let block = case.block();
                let one = L2pCase {
                    kind: one_kind,
                    p,
                    q: p,
                    targets: case.targets.clone(),
                    rows: case.rows.clone(),
                    first_leaf: case.first_leaf,
                    first_box: case.first_box,
                    locals: case
                        .locals
                        .chunks(block)
                        .flat_map(|b| b[v * planes * stride..(v + 1) * planes * stride].to_vec())
                        .collect(),
                };
                let zeros = vec![0.0; one.output_len(gradients)];
                let single = run_l2p(device, &one, layout, gradients, &zeros, &[]).unwrap();
                let (o1, om) = (one.kind.output_columns(), kind.output_columns());
                for (leaf, t) in case.targets.iter().enumerate() {
                    let nt = t.len();
                    let (c1, cm) = (one.chunk(leaf, gradients), case.chunk(leaf, gradients));
                    let cols = o1;
                    let first = v * cols;
                    assert_bits(
                        "l2p: vector v's potentials against the one-vector launch",
                        &all[cm + first * nt..cm + (first + cols) * nt],
                        &single[c1..c1 + cols * nt],
                    );
                    if gradients {
                        assert_bits(
                            "l2p: vector v's gradients against the one-vector launch",
                            &all[cm + om * nt + 3 * first * nt
                                ..cm + om * nt + 3 * (first + cols) * nt],
                            &single[c1 + o1 * nt..c1 + o1 * nt + 3 * cols * nt],
                        );
                    }
                }
            }
        }
    }
}

/// Splits, repeats, the stride, the potentials with and without gradients, and the layouts,
/// bit for bit.
fn identities(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7304);
    let p = 10;
    for kind in [
        HelmholtzLeafKind::Complex {
            k: [2.0, 0.5],
            charges: 2,
            vectors: 1,
            multipole_planes: 2,
        },
        HelmholtzLeafKind::Yukawa {
            kappa: 4.0,
            columns: 1,
        },
    ] {
        let layout = default_layout(device.info(), p);
        // P2M: split at every row, repeated, and the stride q = p + 3.
        let case = P2mCase::new(&mut rng, kind, p, p, &[11, 0, 30, 4]);
        let initial: Vec<f64> = (0..case.rows.len() * case.block())
            .map(|_| uniform(&mut rng))
            .collect();
        let whole = run_p2m(device, &case, layout, &initial, &[]).unwrap();
        let again = run_p2m(device, &case, layout, &initial, &[]).unwrap();
        assert_bits("p2m: repeated launches", &again, &whole);
        let rows: Vec<usize> = (1..case.rows.len()).collect();
        let split = run_p2m(device, &case, layout, &initial, &rows).unwrap();
        assert_bits("p2m: a call split at every row", &split, &whole);
        for other in layouts(device, p, true) {
            let got = run_p2m(device, &case, other, &initial, &[]).unwrap();
            assert_same("p2m: the layouts", &got, &whole);
        }
        let wide = P2mCase {
            q: p + 3,
            leaves: case.leaves.clone(),
            rows: case.rows.clone(),
            ..case
        };
        let zeros = vec![0.0; wide.rows.len() * wide.block()];
        let got = run_p2m(device, &wide, layout, &zeros, &[]).unwrap();
        let narrow = vec![0.0; case.rows.len() * case.block()];
        let want = run_p2m(device, &case, layout, &narrow, &[]).unwrap();
        let (len, sw, sn) = ((p + 1) * (p + 1), wide.stride(), case.stride());
        let planes = kind.multipole_planes();
        for t in 0..case.rows.len() {
            for a in 0..planes {
                let g = t * wide.block() + a * sw;
                let w = t * case.block() + a * sn;
                assert_bits(
                    "p2m: the first degrees at stride q > p",
                    &got[g..g + len],
                    &want[w..w + len],
                );
            }
        }
        // Adding: from random initial values, the output from zero plus them; the wide case's
        // slots beyond the first degrees untouched.
        let zeros = vec![0.0; case.rows.len() * case.block()];
        let from_zero = run_p2m(device, &case, layout, &zeros, &[]).unwrap();
        let most = case
            .leaves
            .iter()
            .map(|(pts, _)| pts.len())
            .max()
            .unwrap_or(0) as f64;
        for ((g, z), i) in whole.iter().zip(&from_zero).zip(&initial) {
            let limit = 2.0 * (most + 1.0) * U * (i.abs() + z.abs()) + f64::MIN_POSITIVE;
            assert!(
                (g - (z + i)).abs() <= limit,
                "p2m adds: {g} against {z} + {i}"
            );
        }
        let start: Vec<f64> = (0..wide.rows.len() * wide.block())
            .map(|_| uniform(&mut rng))
            .collect();
        let moved = run_p2m(device, &wide, layout, &start, &[]).unwrap();
        for t in 0..case.rows.len() {
            for a in 0..planes {
                let g = t * wide.block() + a * sw;
                assert_bits(
                    "p2m: the slots beyond the first degrees",
                    &moved[g + len..g + sw],
                    &start[g + len..g + sw],
                );
            }
        }
        // L2P: split, repeated, the stride, gradients, layouts.
        let case = L2pCase::new(&mut rng, kind, p, p, &[4, 9, 0, 17, 3]);
        for gradients in [false, true] {
            let initial: Vec<f64> = (0..case.output_len(gradients))
                .map(|_| uniform(&mut rng))
                .collect();
            let whole = run_l2p(device, &case, layout, gradients, &initial, &[]).unwrap();
            let again = run_l2p(device, &case, layout, gradients, &initial, &[]).unwrap();
            assert_bits("l2p: repeated launches", &again, &whole);
            let zeros = vec![0.0; case.output_len(gradients)];
            let from_zero = run_l2p(device, &case, layout, gradients, &zeros, &[]).unwrap();
            for ((g, z), i) in whole.iter().zip(&from_zero).zip(&initial) {
                let limit = 2.0 * U * (i.abs() + z.abs()) + f64::MIN_POSITIVE;
                assert!(
                    (g - (z + i)).abs() <= limit,
                    "l2p adds: {g} against {z} + {i}"
                );
            }
            let rows: Vec<usize> = (1..case.rows.len()).collect();
            let split = run_l2p(device, &case, layout, gradients, &initial, &rows).unwrap();
            assert_bits("l2p: a call split at every row", &split, &whole);
            for other in layouts(device, p, true) {
                let got = run_l2p(device, &case, other, gradients, &initial, &[]).unwrap();
                assert_same("l2p: the layouts", &got, &whole);
            }
            // The stride: q = p + 2 with the first degrees of each plane the narrow locals.
            let (sn, sw) = (case.stride(), (p + 3) * (p + 3));
            let planes = kind.local_planes();
            let mut wide_locals = Vec::new();
            for b in case.locals.chunks(case.block()) {
                for plane in b.chunks(sn) {
                    wide_locals.extend_from_slice(plane);
                    wide_locals.extend((sn..sw).map(|_| uniform(&mut rng)));
                }
            }
            assert_eq!(wide_locals.len() % (planes * sw), 0);
            let wide = L2pCase {
                q: p + 2,
                targets: case.targets.clone(),
                rows: case.rows.clone(),
                locals: wide_locals,
                ..case
            };
            let got = run_l2p(device, &wide, layout, gradients, &initial, &[]).unwrap();
            assert_bits("l2p: the first degrees at stride q > p", &got, &whole);
        }
        // The potentials with gradients are those without.
        let zeros = vec![0.0; case.output_len(false)];
        let plain = run_l2p(device, &case, layout, false, &zeros, &[]).unwrap();
        let zeros = vec![0.0; case.output_len(true)];
        let with = run_l2p(device, &case, layout, true, &zeros, &[]).unwrap();
        let o = kind.output_columns();
        for (leaf, t) in case.targets.iter().enumerate() {
            let nt = t.len();
            let (a, b) = (case.chunk(leaf, false), case.chunk(leaf, true));
            // Another kernel (the gradients a comptime flag): bit for bit.
            assert_same(
                "l2p: the potentials with gradients",
                &with[b..b + o * nt],
                &plain[a..a + o * nt],
            );
        }
    }
}

/// An empty call launches nothing; the refusals.
fn empty_and_refusals(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7305);
    let p = 4;
    let kind = HelmholtzLeafKind::Complex {
        k: [1.0, 0.0],
        charges: 1,
        vectors: 1,
        multipole_planes: 2,
    };
    let layout = default_layout(device.info(), p);
    // Rows without entries: no launch, the multipoles untouched.
    let mut case = P2mCase::new(&mut rng, kind, p, p, &[0, 3]);
    case.rows = vec![None, None, None];
    let initial: Vec<f64> = (0..case.rows.len() * case.block())
        .map(|_| uniform(&mut rng))
        .collect();
    let launches = device.counters().launches;
    let got = run_p2m(device, &case, layout, &initial, &[]).unwrap();
    assert_eq!(
        device.counters().launches,
        launches,
        "p2m: an empty call launches"
    );
    assert_bits("p2m: an empty call", &got, &initial);
    let mut l2p = L2pCase::new(&mut rng, kind, p, p, &[1, 2, 3]);
    l2p.rows = vec![None, None];
    let initial: Vec<f64> = (0..l2p.output_len(true))
        .map(|_| uniform(&mut rng))
        .collect();
    let launches = device.counters().launches;
    let got = run_l2p(device, &l2p, layout, true, &initial, &[]).unwrap();
    assert_eq!(
        device.counters().launches,
        launches,
        "l2p: an empty call launches"
    );
    assert_bits("l2p: an empty call", &got, &initial);
    // Refusals: a degree above the largest, a tile larger than the cube, no units, f32.
    let case = P2mCase::new(&mut rng, kind, p, p, &[3]);
    let initial = vec![0.0; case.rows.len() * case.block()];
    for (bad, what) in [
        (
            LeafLayout::Cube { units: 2, tile: 3 },
            "a tile above the units",
        ),
        (LeafLayout::Cube { units: 0, tile: 0 }, "no units"),
    ] {
        let refused = run_p2m(device, &case, bad, &initial, &[]);
        assert!(
            matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
            "p2m: {what}: {refused:?}"
        );
    }
    let high = P2mCase::new(&mut rng, kind, 511, 511, &[1]);
    let initial = vec![0.0; high.rows.len() * high.block()];
    let refused = run_p2m(device, &high, layout, &initial, &[]);
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "p2m: degree 511: {refused:?}"
    );
    // L2P: a cube of no units and a degree above the largest.
    let case = L2pCase::new(&mut rng, kind, p, p, &[1, 2]);
    let initial = vec![0.0; case.output_len(false)];
    let refused = run_l2p(
        device,
        &case,
        LeafLayout::Cube { units: 0, tile: 0 },
        false,
        &initial,
        &[],
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "l2p: a cube of no units: {refused:?}"
    );
    let high = L2pCase::new(&mut rng, kind, 511, 511, &[1, 2]);
    let initial = vec![0.0; high.output_len(false)];
    let refused = run_l2p(device, &high, layout, false, &initial, &[]);
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "l2p: degree 511: {refused:?}"
    );
    // An L2P entry below first_box adds nothing.
    let mut below = L2pCase::new(&mut rng, kind, p, p, &[1, 4, 5]);
    below.rows[0] = Some(0);
    let initial: Vec<f64> = (0..below.output_len(true))
        .map(|_| uniform(&mut rng))
        .collect();
    let got = run_l2p(device, &below, layout, true, &initial, &[]).unwrap();
    let (a, b) = (below.chunk(1, true), below.chunk(2, true));
    assert_bits("l2p: an entry below first_box", &got[a..b], &initial[a..b]);
    // Panics: q < p, a source store of the wrong length.
    let short = P2mCase::new(&mut rng, kind, p, p - 1, &[2]);
    let initial = vec![0.0; short.rows.len() * short.block()];
    let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_p2m(device, &short, layout, &initial, &[])
    }));
    assert!(caught.is_err(), "p2m: q < p must panic");
    let mut wrong = P2mCase::new(&mut rng, kind, p, p, &[2]);
    wrong.leaves[0].1.pop();
    let initial = vec![0.0; wrong.rows.len() * wrong.block()];
    let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_p2m(device, &wrong, layout, &initial, &[])
    }));
    assert!(caught.is_err(), "p2m: a short source store must panic");
    // f32 (Helmholtz CH7.7, refused before it): the same small P2M and L2P run in f32 and agree with
    // f64's within the contract's C (p + 1) u of f32, relative to the largest value (C = 10).
    let wide = small_p2m_l2p::<f64>(device, layout, kind, p);
    let narrow = small_p2m_l2p::<f32>(device, layout, kind, p);
    let bound = 10.0 * (p + 1) as f64 * f64::from(f32::EPSILON);
    for (what, (a, b)) in ["p2m", "l2p"]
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

/// One source's P2M at degree `p` in `T` (Helmholtz CH7.7), and that expansion's L2P as a local at
/// one target, downloaded in f64: the small calls of [`empty_and_refusals`].
fn small_p2m_l2p<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    kind: HelmholtzLeafKind,
    p: usize,
) -> (Vec<f64>, Vec<f64>) {
    let round = |values: &[f64]| values.iter().map(|&x| T::round_from(x)).collect::<Vec<T>>();
    let zero = T::round_from(0.0);
    let w = kind.charge_columns();
    let mut point = vec![0.1, 0.2, 0.3];
    point.extend((0..w).map(|c| 1.0 - 0.5 * c as f64));
    let offsets = PointOffsets::upload(device, &[0, 1]).unwrap();
    let view = IndexView::upload(device, &[0, 1], &[0], 1).unwrap();
    let sources = device.upload(&round(&point)).unwrap();
    let count = match kind {
        HelmholtzLeafKind::Complex { vectors, .. } => vectors,
        HelmholtzLeafKind::Yukawa { columns, .. } => columns,
    };
    let n = (p + 1) * (p + 1);
    let len = kind.multipole_planes() * n * count;
    let mut expansion = device.upload(&vec![zero; len]).unwrap();
    let inputs = HelmholtzP2mInputs {
        view: &view,
        source_offsets: &offsets,
        sources: sources.as_slice(),
        source_kind: SourceKind::Charges,
        kind,
        level: kernel_level(kind),
        degree: p,
        stride_degree: p,
    };
    helmholtz_p2m(device, layout, &inputs, expansion.as_slice_mut()).unwrap();
    let mut multipole = vec![zero; len];
    device
        .download(expansion.as_slice(), &mut multipole)
        .unwrap();
    // A local of fixed values, decaying with the degree.
    let values: Vec<f64> = (0..kind.local_planes() * n * count)
        .map(|i| (1.0 + (i % 7) as f64) / (1.0 + (i % n) as f64).powi(2))
        .collect();
    let local = device.upload(&round(&values)).unwrap();
    let input = device.upload(&round(&[0.4, -0.3, 0.2])).unwrap();
    let mut output = device.upload(&vec![zero; kind.output_columns()]).unwrap();
    let inputs = HelmholtzL2pInputs {
        view: &view,
        first_leaf: 0,
        first_box: 0,
        target_offsets: &offsets,
        target_input: input.as_slice(),
        kind,
        level: kernel_level(kind),
        degree: p,
        stride_degree: p,
    };
    helmholtz_l2p(
        device,
        layout,
        false,
        &inputs,
        local.as_slice(),
        output.as_slice_mut(),
    )
    .unwrap();
    let mut potential = vec![zero; kind.output_columns()];
    device.download(output.as_slice(), &mut potential).unwrap();
    let widen = |values: Vec<T>| values.into_iter().map(DeviceFloat::widen).collect();
    (widen(multipole), widen(potential))
}

/// The large degrees: p = 120, 245 and 300 at k̂ a = 108, 216 and 260 (the capacities 128, 256
/// and 512).
fn large_degrees(device: &mut Device) {
    let mut rng = SplitMix64::new(0x7e57_7306);
    let root3 = 3f64.sqrt();
    let (mut worst_m, mut worst_l): (f64, f64) = (0.0, 0.0);
    for (p, ka) in [(120, 108.0), (245, 216.0), (300, 260.0)] {
        for kind in [
            HelmholtzLeafKind::Complex {
                k: [ka / root3, 0.0],
                charges: 2,
                vectors: 1,
                multipole_planes: 2,
            },
            HelmholtzLeafKind::Complex {
                k: [ka / root3, 1.0],
                charges: 1,
                vectors: 1,
                multipole_planes: 2,
            },
            HelmholtzLeafKind::Yukawa {
                kappa: ka / root3,
                columns: 1,
            },
        ] {
            let layout = default_layout(device.info(), p);
            let case = P2mCase::new(&mut rng, kind, p, p, &[9]);
            worst_m = worst_m.max(check_p2m(device, &case, layout));
            let case = L2pCase::new(&mut rng, kind, p, p, &[1, 9]);
            let (phi, grad) = check_l2p(device, &case, layout, true);
            worst_l = worst_l.max(phi).max(grad);
        }
    }
    println!("large degrees: p2m worst {worst_m:.3}, l2p worst {worst_l:.3} of C = {C}");
}

tests_on!(
    cuda: p2m_against_the_reference,
    l2p_against_the_reference,
    several_vectors,
    identities,
    empty_and_refusals,
    large_degrees,
);
