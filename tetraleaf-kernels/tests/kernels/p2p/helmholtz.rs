//! The device P2P of the Helmholtz family (Helmholtz CH7.2b1) on the GPU layouts the backend
//! runs (`Cube`, `Plane`), in f64, potential only and with gradients, on the complex path (real
//! and complex charges, real and complex k̂) and Yukawa's real path.
//!
//! Error measures (the host kernel's contract, docs/design/simd-p2p.md §4.12):
//! - **pair terms**, against `tetraleaf_ref::helmholtz::p2p::{p2p, p2p_yukawa}` in f64: each part
//!   of φ̂ relative to |q| e^{−Im(k̂) r}/r within (32 + 12 |k̂| r) u_T, each part of each component
//!   of ĝ relative to |q| (1 + |k̂| r) e^{−Im(k̂) r}/r² within (66 + 12 |k̂| r) u_T, over the
//!   kernel domain 2⁻¹⁰⁸ ≤ r² ≤ 2⁷ with Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512; the largest errors
//!   are printed in the host table's form (u_T at |k̂| r < 1, u_T per unit |k̂| r above). This
//!   test is the rule that adopts CubeCL's sine, cosine and exponential (CH7.2b1's plan);
//! - **sums**, against `direct_sum` (and `direct_sum_yukawa`) in f64 on the inputs as the host
//!   maps them (ŷ = fl(ĉ + r̂ u_s)): per target and part the error relative to the sum of its
//!   term magnitudes (Σ |q| e^{−Im(k̂) r}/r for φ̂, Σ |q| (1 + |k̂| r) e^{−Im(k̂) r}/r² for ĝ)
//!   within 1e-14, or within twice the error of the reference (`p2p`) on the same inputs in the
//!   same order where that is larger;
//! - **bits**: the entries of each row split over two launches, repeated launches, vector v of a
//!   launch against the one-vector launch on vector v, the layouts against each other, a
//!   coincident pair, an empty call.
//!
//! Every test prints the device and, per layout, its worst errors.

use tetraleaf_kernels::helmholtz_p2p::{HelmholtzP2pInputs, HelmholtzP2pKind, helmholtz_p2p};
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::view::{IndexView, LeafCoordinates, PointOffsets};
use tetraleaf_kernels::{Device, DeviceBuffer, KernelError, Precision, SourceKind};
use tetraleaf_math::Complex;
use tetraleaf_ref::helmholtz::p2p::{direct_sum, direct_sum_yukawa, p2p as ref_p2p, p2p_yukawa};

use super::{fmm_rows, frame, layouts, sizes};
use crate::common::{Draws, SplitMix64, tests_on};

/// u_T of f64.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// The sum tolerance in f64.
const SUM_TOLERANCE: f64 = 1e-14;

type C = Complex<f64>;

/// The layouts of `device` (the GPU layouts; the CPU layout went with Helmholtz CHA.19).
fn gpu_layouts(device: &Device) -> Vec<P2pLayout> {
    layouts(device)
}

/// A leaf of a Helmholtz test problem: its key, its sources (leaf-scaled) with w =
/// [`HelmholtzP2pKind::charge_columns`] real charges per point, point-major (empty without
/// charges), with dipoles (Helmholtz CH7.2b2) 3w moment values per point (point j, component a,
/// column or part v at 3w j + w a + v; empty without), and its targets.
#[derive(Clone, Debug)]
struct Leaf {
    key: (u32, [u32; 3]),
    sources: Vec<[f64; 3]>,
    charges: Vec<f64>,
    moments: Vec<f64>,
    targets: Vec<[f64; 3]>,
}

/// One level's call: the leaves, the near rows of the target leaves `first..`, the path and
/// the strengths of the source store.
#[derive(Clone, Debug)]
struct Problem {
    leaves: Vec<Leaf>,
    first: usize,
    rows: Vec<Vec<u32>>,
    kind: HelmholtzP2pKind,
    source_kind: SourceKind,
}

impl Problem {
    /// The point offsets of the source store and of the target stores.
    fn offsets(&self) -> (Vec<u32>, Vec<u32>) {
        let scan = |count: &dyn Fn(&Leaf) -> usize| -> Vec<u32> {
            std::iter::once(0)
                .chain(self.leaves.iter().scan(0u32, |total, leaf| {
                    *total += count(leaf) as u32;
                    Some(*total)
                }))
                .collect()
        };
        (scan(&|l| l.sources.len()), scan(&|l| l.targets.len()))
    }

    /// Values per target point in the output.
    fn per_point(&self, gradients: bool) -> usize {
        self.kind.output_columns() * if gradients { 4 } else { 1 }
    }

    /// The value range of leaf j's chunk in the target output store.
    fn output_range(&self, j: usize, gradients: bool) -> std::ops::Range<usize> {
        let p = self.per_point(gradients);
        let before: usize = self.leaves[..j].iter().map(|l| l.targets.len()).sum();
        p * before..p * (before + self.leaves[j].targets.len())
    }

    /// Output values in total.
    fn output_len(&self, gradients: bool) -> usize {
        self.per_point(gradients) * self.leaves.iter().map(|l| l.targets.len()).sum::<usize>()
    }

    /// The sources of row r in the order the kernel adds them, mapped as the host maps them
    /// (ŷ = fl(ĉ + r̂ u_s), u_s for the leaf itself), with their charge rows.
    fn row_sources(&self, r: usize) -> (Vec<[f64; 3]>, Vec<f64>) {
        let target = self.first + r;
        let (mut y, mut q) = (Vec::new(), Vec::new());
        for &j in &self.rows[r] {
            let leaf = &self.leaves[j as usize];
            if j as usize == target {
                y.extend(&leaf.sources);
            } else {
                let (c, ratio) = frame(leaf.key, self.leaves[target].key);
                y.extend(
                    leaf.sources
                        .iter()
                        .map(|u| std::array::from_fn(|k| c[k] + ratio * u[k])),
                );
            }
            q.extend(&leaf.charges);
        }
        (y, q)
    }

    /// The moment values of row r's sources in the order the kernel adds them, in the target's
    /// units: r̂(s|t) d̂ (exact, a power of two), d̂ for the leaf itself.
    fn row_moments(&self, r: usize) -> Vec<f64> {
        let target = self.first + r;
        let mut d = Vec::new();
        for &j in &self.rows[r] {
            let leaf = &self.leaves[j as usize];
            let ratio = if j as usize == target {
                1.0
            } else {
                frame(leaf.key, self.leaves[target].key).1
            };
            d.extend(leaf.moments.iter().map(|m| ratio * m));
        }
        d
    }
}

/// A problem on the device.
struct OnDevice {
    source_kind: SourceKind,
    near: IndexView,
    leaves: LeafCoordinates,
    source_offsets: PointOffsets,
    target_offsets: PointOffsets,
    sources: DeviceBuffer<f64>,
    target_input: DeviceBuffer<f64>,
    output: DeviceBuffer<f64>,
}

/// Uploads `problem` with the near view `rows` (of target leaves from `problem.first`) and the
/// target output `output`.
fn upload(device: &mut Device, problem: &Problem, rows: &[Vec<u32>], output: &[f64]) -> OnDevice {
    let (so, to) = problem.offsets();
    let mut sources = Vec::new();
    let mut input = Vec::new();
    for leaf in &problem.leaves {
        sources.extend(leaf.sources.iter().flatten());
        if problem.source_kind.has_charges() {
            sources.extend(&leaf.charges);
        }
        if problem.source_kind.has_dipoles() {
            sources.extend(&leaf.moments);
        }
        input.extend(leaf.targets.iter().flatten());
    }
    let row_offsets: Vec<u32> = std::iter::once(0)
        .chain(rows.iter().scan(0u32, |total, row| {
            *total += row.len() as u32;
            Some(*total)
        }))
        .collect();
    let entries: Vec<u32> = rows.iter().flatten().copied().collect();
    let keys: Vec<(u32, [u32; 3])> = problem.leaves.iter().map(|l| l.key).collect();
    OnDevice {
        source_kind: problem.source_kind,
        near: IndexView::upload(device, &row_offsets, &entries, problem.leaves.len()).unwrap(),
        leaves: LeafCoordinates::upload(device, &keys).unwrap(),
        source_offsets: PointOffsets::upload(device, &so).unwrap(),
        target_offsets: PointOffsets::upload(device, &to).unwrap(),
        sources: device.upload(&sources).unwrap(),
        target_input: device.upload(&input).unwrap(),
        output: device.upload(output).unwrap(),
    }
}

/// Launches the call of `on` for the rows from `first`, adding into its output.
fn launch(
    device: &mut Device,
    on: &mut OnDevice,
    first: usize,
    kind: HelmholtzP2pKind,
    layout: P2pLayout,
    gradients: bool,
) -> Result<(), KernelError> {
    let inputs = HelmholtzP2pInputs {
        near: &on.near,
        first_leaf: first,
        leaves: &on.leaves,
        source_offsets: &on.source_offsets,
        sources: on.sources.as_slice(),
        target_offsets: &on.target_offsets,
        target_input: on.target_input.as_slice(),
        kind,
        source_kind: on.source_kind,
    };
    helmholtz_p2p(device, layout, gradients, &inputs, on.output.as_slice_mut())
}

/// The output store of `on`, downloaded.
fn download(device: &mut Device, on: &OnDevice) -> Vec<f64> {
    let mut out = vec![0.0; on.output.len()];
    device.download(on.output.as_slice(), &mut out).unwrap();
    out
}

/// Runs `problem` from `initial` (zeros if `None`) and returns the output store.
fn run(
    device: &mut Device,
    problem: &Problem,
    layout: P2pLayout,
    gradients: bool,
    initial: Option<&[f64]>,
) -> Vec<f64> {
    let zeros = vec![0.0; problem.output_len(gradients)];
    let mut on = upload(device, problem, &problem.rows, initial.unwrap_or(&zeros));
    launch(
        device,
        &mut on,
        problem.first,
        problem.kind,
        layout,
        gradients,
    )
    .unwrap();
    download(device, &on)
}

/// The wavenumber of a path as a complex number (κ̂ i for Yukawa).
fn wavenumber(kind: HelmholtzP2pKind) -> C {
    match kind {
        HelmholtzP2pKind::Complex { k, .. } => C::new(k[0], k[1]),
        HelmholtzP2pKind::Yukawa { kappa, .. } => C::new(0.0, kappa),
    }
}

/// Output column `col`'s potentials (one per target) and gradients of a leaf's chunk.
fn column(
    chunk: &[f64],
    n: usize,
    o: usize,
    col: usize,
    gradients: bool,
) -> (Vec<f64>, Vec<[f64; 3]>) {
    let phi = chunk[col * n..(col + 1) * n].to_vec();
    let grad = if gradients {
        (0..n)
            .map(|i| std::array::from_fn(|k| chunk[o * n + 3 * (col * n + i) + k]))
            .collect()
    } else {
        Vec::new()
    };
    (phi, grad)
}

/// The cube's (vector's or column's) charges of a row's charge rows: complex values, Im 0 on
/// Yukawa's path and for real charges.
fn cube_charges(kind: HelmholtzP2pKind, rows: &[f64], v: usize) -> Vec<C> {
    let w = kind.charge_columns();
    rows.chunks_exact(w)
        .map(|q| match kind {
            HelmholtzP2pKind::Complex { charges: 2, .. } => C::new(q[2 * v], q[2 * v + 1]),
            HelmholtzP2pKind::Complex { .. } | HelmholtzP2pKind::Yukawa { .. } => C::new(q[v], 0.0),
        })
        .collect()
}

/// The cubes along z (vectors or columns) and the output columns of cube v's real part and,
/// on the complex path, its imaginary part.
fn cube_columns(kind: HelmholtzP2pKind) -> Vec<(usize, Option<usize>)> {
    match kind {
        HelmholtzP2pKind::Complex { vectors, .. } => {
            (0..vectors).map(|v| (2 * v, Some(2 * v + 1))).collect()
        }
        HelmholtzP2pKind::Yukawa { columns, .. } => (0..columns).map(|v| (v, None)).collect(),
    }
}

/// The reference's term or sum of one target for one cube's charges, in f64, by
/// `tetraleaf_ref::helmholtz::p2p` (`compensated`: `direct_sum`, else `p2p`).
fn reference(
    kind: HelmholtzP2pKind,
    y: &[[f64; 3]],
    q: &[C],
    x: [f64; 3],
    compensated: bool,
) -> (C, [C; 3]) {
    let zero = C::new(0.0, 0.0);
    let (mut phi, mut grad) = ([zero], [[zero; 3]]);
    match kind {
        HelmholtzP2pKind::Complex { k, .. } => {
            let k = C::new(k[0], k[1]);
            if compensated {
                direct_sum(k, y, q, &[x], &mut phi, Some(&mut grad));
            } else {
                ref_p2p(k, y, q, &[x], &mut phi, Some(&mut grad));
            }
        }
        HelmholtzP2pKind::Yukawa { kappa, .. } => {
            let re: Vec<f64> = q.iter().map(|q| q.re).collect();
            let (mut p, mut g) = ([0.0], [[0.0; 3]]);
            if compensated {
                direct_sum_yukawa(kappa, y, &re, &[x], &mut p, Some(&mut g));
            } else {
                p2p_yukawa(kappa, y, &re, &[x], &mut p, Some(&mut g));
            }
            phi[0] = C::new(p[0], 0.0);
            grad[0] = g[0].map(|g| C::new(g, 0.0));
        }
    }
    (phi[0], grad[0])
}

/// The term magnitudes of a target: Σ |q| e^{−Im(k̂) r}/r and Σ |q| (1 + |k̂| r) e^{−Im(k̂) r}/r²
/// over its sources (coincident pairs excluded).
fn magnitudes(k: C, y: &[[f64; 3]], q: &[C], x: [f64; 3]) -> (f64, f64) {
    let (mut mp, mut mg) = (0.0, 0.0);
    for (y, q) in y.iter().zip(q) {
        let r = (0..3).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>().sqrt();
        if r == 0.0 {
            continue;
        }
        let e = q.norm() * (-k.im * r).exp();
        mp += e / r;
        mg += e * (1.0 + k.norm() * r) / (r * r);
    }
    (mp, mg)
}

/// The kernel's output of a row's targets for one cube, from its chunk: (φ̂, ĝ) per target.
fn device_values(
    problem: &Problem,
    output: &[f64],
    j: usize,
    (re, im): (usize, Option<usize>),
    gradients: bool,
) -> Vec<(C, [C; 3])> {
    let n = problem.leaves[j].targets.len();
    let o = problem.kind.output_columns();
    let chunk = &output[problem.output_range(j, gradients)];
    let (pr, gr) = column(chunk, n, o, re, gradients);
    let (pi, gi) = match im {
        Some(im) => column(chunk, n, o, im, gradients),
        None => (vec![0.0; n], vec![[0.0; 3]; n]),
    };
    (0..n)
        .map(|i| {
            let grad = if gradients {
                std::array::from_fn(|k| C::new(gr[i][k], gi.get(i).map_or(0.0, |g| g[k])))
            } else {
                [C::new(0.0, 0.0); 3]
            };
            (C::new(pr[i], pi[i]), grad)
        })
        .collect()
}

/// Asserts that two output stores hold the same bits.
fn assert_same_bits(what: &str, got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{what}: lengths");
    let differ = got
        .iter()
        .zip(want)
        .filter(|(a, b)| a.to_bits() != b.to_bits())
        .count();
    assert_eq!(
        differ,
        0,
        "{what}: {differ} of {} values differ in their bits",
        got.len()
    );
}

/// A uniform value in [0, 1).
fn uniform(rng: &mut SplitMix64) -> f64 {
    (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64
}

/// A charge with 2⁻²⁰ ≤ |q| ≤ 1 and a random sign (zero one time in 64).
fn charge(rng: &mut SplitMix64) -> f64 {
    if rng.below(64) == 0 {
        return 0.0;
    }
    let sign = if rng.below(2) == 0 { 1.0 } else { -1.0 };
    sign * 2f64.powf(-20.0 * uniform(rng))
}

/// The paths of the tests at `k`: the complex path with real and with complex charges (one
/// vector), and Yukawa's at κ̂ = Im k (one column) where Re k is 0.
fn kinds_at(k: [f64; 2], vectors: usize) -> Vec<HelmholtzP2pKind> {
    let mut kinds = vec![
        HelmholtzP2pKind::Complex {
            k,
            charges: 1,
            vectors,
        },
        HelmholtzP2pKind::Complex {
            k,
            charges: 2,
            vectors,
        },
    ];
    if k[0] == 0.0 && k[1] > 0.0 {
        kinds.push(HelmholtzP2pKind::Yukawa {
            kappa: k[1],
            columns: vectors,
        });
    }
    kinds
}

/// The largest errors of the pair terms, in the host table's form.
#[derive(Clone, Copy, Debug, Default)]
struct Worst {
    /// u_T at |k̂| r < 1: φ̂, ĝ.
    small: [f64; 2],
    /// u_T per unit |k̂| r at |k̂| r ≥ 1: φ̂, ĝ.
    per_kr: [f64; 2],
    /// The largest error over its bound: φ̂, ĝ.
    ratio: [f64; 2],
}

impl Worst {
    fn add(&mut self, part: usize, error: f64, kr: f64, bound: f64) {
        let error = if error.is_nan() { f64::INFINITY } else { error };
        if kr < 1.0 {
            self.small[part] = self.small[part].max(error);
        } else {
            self.per_kr[part] = self.per_kr[part].max(error / kr);
        }
        self.ratio[part] = self.ratio[part].max(error / bound);
    }
}

/// Pair terms: one source and one target per row (the leaf itself, unmapped), r² log-uniform
/// over 2⁻¹⁰⁸ … 2⁷, at Re k̂ ∈ {0, 10⁻³, 1, 30, 300, 1000} and Im k̂ ∈ {0, 0.1, 10, 100} with
/// real and complex charges, and Yukawa's path at κ̂ ∈ {10⁻³, 1, 10, 100}; every term with
/// Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512 within the contract.
fn pair_terms(device: &mut Device) {
    let count = 4096;
    let mut rng = SplitMix64::new(0x4e1_0001);
    let mut leaves = Vec::with_capacity(count);
    while leaves.len() < count {
        let scale = 2f64.powf(-(rng.below(40) as f64));
        let y: [f64; 3] = [0; 3].map(|_| scale * (2.0 * uniform(&mut rng) - 1.0));
        let mut dir: [f64; 3] = [0; 3].map(|_| 2.0 * uniform(&mut rng) - 1.0);
        let norm = dir.iter().map(|v| v * v).sum::<f64>().sqrt();
        let len = 2f64.powf(-54.0 + 57.5 * uniform(&mut rng));
        dir = dir.map(|v| v / norm * len);
        let x: [f64; 3] = std::array::from_fn(|k| y[k] + dir[k]);
        let r2: f64 = (0..3).map(|k| (x[k] - y[k]).powi(2)).sum();
        if !(2f64.powi(-108)..=2f64.powi(7)).contains(&r2) {
            continue;
        }
        leaves.push(Leaf {
            key: (0, [0; 3]),
            sources: vec![y],
            charges: vec![charge(&mut rng), charge(&mut rng)],
            moments: Vec::new(),
            targets: vec![x],
        });
    }
    let mut wavenumbers = Vec::new();
    for re in [0.0, 1e-3, 1.0, 30.0, 300.0, 1000.0] {
        for im in [0.0, 0.1, 10.0, 100.0] {
            if re > 0.0 || im > 0.0 {
                wavenumbers.push([re, im]);
            }
        }
    }
    wavenumbers.push([0.0, 1e-3]);
    for (layout, gradients) in gpu_layouts(device)
        .into_iter()
        .flat_map(|layout| [(layout, false), (layout, true)])
    {
        let mut worst = Worst::default();
        let mut checked = 0usize;
        for &k in &wavenumbers {
            for kind in kinds_at(k, 1) {
                let before = checked;
                let w = kind.charge_columns();
                let problem = Problem {
                    leaves: leaves
                        .iter()
                        .map(|l| Leaf {
                            charges: l.charges[..w].to_vec(),
                            ..l.clone()
                        })
                        .collect(),
                    first: 0,
                    rows: (0..count).map(|r| vec![r as u32]).collect(),
                    kind,
                    source_kind: SourceKind::Charges,
                };
                let output = run(device, &problem, layout, gradients, None);
                let kc = wavenumber(kind);
                for (r, leaf) in problem.leaves.iter().enumerate() {
                    let (x, y) = (leaf.targets[0], leaf.sources[0]);
                    let rr = (0..3).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>().sqrt();
                    if kc.re * rr > 1024.0 || kc.im * rr > 512.0 {
                        continue;
                    }
                    let q = cube_charges(kind, &leaf.charges, 0);
                    let (want_phi, want_grad) = reference(kind, &[y], &q, x, false);
                    let (got_phi, got_grad) =
                        device_values(&problem, &output, r, cube_columns(kind)[0], gradients)[0];
                    let kr = kc.norm() * rr;
                    let decay = (-kc.im * rr).exp();
                    let qn = q[0].norm();
                    if qn == 0.0 {
                        assert!(
                            got_phi == C::new(0.0, 0.0)
                                && got_grad.iter().all(|g| *g == C::new(0.0, 0.0)),
                            "{layout}: q = 0 gives a nonzero term"
                        );
                        continue;
                    }
                    let scale_phi = qn * decay / rr;
                    let scale_grad = qn * (1.0 + kr) * decay / (rr * rr);
                    let bound_phi = 32.0 + 12.0 * kr;
                    let bound_grad = 66.0 + 12.0 * kr;
                    for (got, want) in [(got_phi.re, want_phi.re), (got_phi.im, want_phi.im)] {
                        worst.add(0, (got - want).abs() / scale_phi / U, kr, bound_phi);
                    }
                    for kk in (0..3).filter(|_| gradients) {
                        for (got, want) in [
                            (got_grad[kk].re, want_grad[kk].re),
                            (got_grad[kk].im, want_grad[kk].im),
                        ] {
                            worst.add(1, (got - want).abs() / scale_grad / U, kr, bound_grad);
                        }
                    }
                    checked += 1;
                }
                // Every path checks most of its pairs (the rest lie beyond the domain).
                assert!(
                    checked - before >= count / 4,
                    "{layout}, {kind:?}: only {} terms in the domain",
                    checked - before
                );
            }
        }
        println!(
            "  {layout}, gradients {gradients}: {checked} terms; |k̂| r < 1: φ̂ {:.2} u_T, ĝ {:.2} u_T (bounds 32, 66); per unit \
             |k̂| r: φ̂ {:.2}, ĝ {:.2} (bound 12); worst over bound φ̂ {:.3}, ĝ {:.3}",
            worst.small[0],
            worst.small[1],
            worst.per_kr[0],
            worst.per_kr[1],
            worst.ratio[0],
            worst.ratio[1]
        );
        assert!(
            worst.ratio[0] <= 1.0 && worst.ratio[1] <= 1.0,
            "{layout}: the pair terms outside the contract: {worst:?}"
        );
    }
}

/// FMM-shaped rows (Laplace's `fmm_rows`: a target leaf on level 2, 9 or 16, its neighbours on
/// its own, the coarser and the finer level, coincident pairs, leaves from 0 to three tiles + 1)
/// with `columns` charges per point.
fn helmholtz_rows(rng: &mut SplitMix64, tile: usize, kind: HelmholtzP2pKind) -> Problem {
    let laplace = fmm_rows::<f64>(rng, &sizes(tile), 4096);
    let w = kind.charge_columns();
    let leaves = laplace
        .leaves
        .iter()
        .map(|l| Leaf {
            key: l.key,
            sources: l.sources.clone(),
            charges: (0..w * l.sources.len()).map(|_| charge(rng)).collect(),
            moments: Vec::new(),
            targets: l.targets.clone(),
        })
        .collect();
    Problem {
        leaves,
        first: laplace.first,
        rows: laplace.rows,
        kind,
        source_kind: SourceKind::Charges,
    }
}

/// Sums: FMM-shaped rows at k̂ = 0.1, 1 and 10 + i with real and complex charges and two vectors,
/// and Yukawa's path at κ̂ = 1 with two columns, against `direct_sum`.
fn sums(device: &mut Device) {
    let mut kinds = Vec::new();
    for k in [[0.1, 0.0], [1.0, 0.0], [10.0, 1.0], [0.0, 1.0]] {
        kinds.extend(kinds_at(k, 2));
    }
    for (layout, gradients) in gpu_layouts(device)
        .into_iter()
        .flat_map(|layout| [(layout, false), (layout, true)])
    {
        let tile = layout.tile(device.info(), Precision::F64);
        let (mut ep, mut eg) = (0.0f64, 0.0f64);
        for (case, &kind) in kinds.iter().enumerate() {
            let mut rng = SplitMix64::new(0x4e1_0002 ^ (tile as u64) << 8 ^ case as u64);
            let problem = helmholtz_rows(&mut rng, tile, kind);
            let output = run(device, &problem, layout, gradients, None);
            let k = wavenumber(kind);
            for r in 0..problem.rows.len() {
                let j = problem.first + r;
                let (y, rows) = problem.row_sources(r);
                for (v, columns) in cube_columns(kind).into_iter().enumerate() {
                    let q = cube_charges(kind, &rows, v);
                    let got = device_values(&problem, &output, j, columns, gradients);
                    for (i, &x) in problem.leaves[j].targets.iter().enumerate() {
                        let (want_phi, want_grad) = reference(kind, &y, &q, x, true);
                        let (ref_phi, ref_grad) = reference(kind, &y, &q, x, false);
                        let (mp, mg) = magnitudes(k, &y, &q, x);
                        let (got_phi, got_grad) = got[i];
                        let parts = |a: C, b: C| [(a.re - b.re).abs(), (a.im - b.im).abs()];
                        for (e, e_ref) in parts(got_phi, want_phi)
                            .into_iter()
                            .zip(parts(ref_phi, want_phi))
                        {
                            let allowed = (SUM_TOLERANCE * mp).max(2.0 * e_ref);
                            assert!(
                                e <= allowed,
                                "{layout}, {kind:?}: row {r} target {i} φ̂ error {e:e} > {allowed:e}"
                            );
                            ep = ep.max(if mp > 0.0 { e / mp } else { 0.0 });
                        }
                        for kk in (0..3).filter(|_| gradients) {
                            for (e, e_ref) in parts(got_grad[kk], want_grad[kk])
                                .into_iter()
                                .zip(parts(ref_grad[kk], want_grad[kk]))
                            {
                                let allowed = (SUM_TOLERANCE * mg).max(2.0 * e_ref);
                                assert!(
                                    e <= allowed,
                                    "{layout}, {kind:?}: row {r} target {i} ĝ error {e:e} > {allowed:e}"
                                );
                                eg = eg.max(if mg > 0.0 { e / mg } else { 0.0 });
                            }
                        }
                    }
                }
            }
        }
        println!(
            "  {layout}, gradients {gradients}: {} paths; worst relative to the term magnitudes φ̂ {ep:.2e}, ĝ {eg:.2e} \
             (bound {SUM_TOLERANCE:e} or twice the reference's)",
            kinds.len()
        );
    }
}

/// Bits: each row's entries over two launches (the second adds into the first's output), a
/// repeated launch, and the layouts against each other, on FMM-shaped rows from random initial
/// outputs.
fn invariance_and_layouts(device: &mut Device) {
    let layouts = gpu_layouts(device);
    for (case, kind) in kinds_at([10.0, 1.0], 2)
        .into_iter()
        .chain(kinds_at([10.0, 0.0], 2))
        .chain(kinds_at([0.0, 3.0], 2))
        .enumerate()
    {
        let mut rng = SplitMix64::new(0x4e1_0003 ^ case as u64);
        let tile = layouts[0].tile(device.info(), Precision::F64);
        let problem = helmholtz_rows(&mut rng, tile, kind);
        for gradients in [false, true] {
            let initial: Vec<f64> = (0..problem.output_len(gradients))
                .map(|_| charge(&mut rng))
                .collect();
            let mut first: Option<Vec<f64>> = None;
            for &layout in &layouts {
                let whole = run(device, &problem, layout, gradients, Some(&initial));
                let again = run(device, &problem, layout, gradients, Some(&initial));
                assert_same_bits(&format!("{layout}, {kind:?}: repeated"), &again, &whole);
                // Each row's entries split in two launches.
                let head: Vec<Vec<u32>> = problem
                    .rows
                    .iter()
                    .map(|r| r[..r.len() / 2].to_vec())
                    .collect();
                let tail: Vec<Vec<u32>> = problem
                    .rows
                    .iter()
                    .map(|r| r[r.len() / 2..].to_vec())
                    .collect();
                let mut on = upload(device, &problem, &head, &initial);
                launch(device, &mut on, problem.first, kind, layout, gradients).unwrap();
                let between = download(device, &on);
                let mut on = upload(device, &problem, &tail, &between);
                launch(device, &mut on, problem.first, kind, layout, gradients).unwrap();
                let split = download(device, &on);
                assert_same_bits(&format!("{layout}, {kind:?}: split rows"), &split, &whole);
                match &first {
                    None => first = Some(whole),
                    Some(want) => {
                        assert_same_bits(&format!("{layout} against {}", layouts[0]), &whole, want)
                    }
                }
            }
        }
        println!("  {kind:?}: split, repeated and every layout bit for bit");
    }
}

/// Several vectors: vector v (or Yukawa's column v) of a three-vector launch equals the
/// one-vector launch on vector v bit for bit.
fn several_vectors(device: &mut Device) {
    for (case, kind) in kinds_at([1.0, 0.5], 3)
        .into_iter()
        .chain(kinds_at([0.0, 2.0], 3))
        .enumerate()
    {
        let layout = gpu_layouts(device)[0];
        let tile = layout.tile(device.info(), Precision::F64);
        let mut rng = SplitMix64::new(0x4e1_0004 ^ case as u64);
        let problem = helmholtz_rows(&mut rng, tile, kind);
        let all = run(device, &problem, layout, true, None);
        let one_kind = match kind {
            HelmholtzP2pKind::Complex { k, charges, .. } => HelmholtzP2pKind::Complex {
                k,
                charges,
                vectors: 1,
            },
            HelmholtzP2pKind::Yukawa { kappa, .. } => {
                HelmholtzP2pKind::Yukawa { kappa, columns: 1 }
            }
        };
        let w = kind.charge_columns();
        let per = one_kind.charge_columns();
        for (v, columns) in cube_columns(kind).into_iter().enumerate() {
            let single = Problem {
                leaves: problem
                    .leaves
                    .iter()
                    .map(|l| Leaf {
                        charges: l
                            .charges
                            .chunks_exact(w)
                            .flat_map(|q| q[per * v..per * (v + 1)].to_vec())
                            .collect(),
                        ..l.clone()
                    })
                    .collect(),
                kind: one_kind,
                ..problem.clone()
            };
            let one = run(device, &single, layout, true, None);
            for j in 0..problem.leaves.len() {
                let got = device_values(&problem, &all, j, columns, true);
                let want = device_values(&single, &one, j, cube_columns(one_kind)[0], true);
                let bits = |values: &[(C, [C; 3])]| -> Vec<u64> {
                    values
                        .iter()
                        .flat_map(|(p, g)| {
                            [p.re, p.im]
                                .into_iter()
                                .chain(g.iter().flat_map(|c| [c.re, c.im]))
                        })
                        .map(f64::to_bits)
                        .collect()
                };
                assert_eq!(bits(&got), bits(&want), "{kind:?}: vector {v} of leaf {j}");
            }
        }
        println!("  {kind:?}: every vector the one-vector launch's bits");
    }
}

/// A coincident pair (the target at its leaf's only source) and a call without rows or entries
/// leave the output's bits as they were.
fn coincident_and_empty(device: &mut Device) {
    let layout = gpu_layouts(device)[0];
    for kind in kinds_at([5.0, 1.0], 1)
        .into_iter()
        .chain(kinds_at([0.0, 1.0], 1))
    {
        let w = kind.charge_columns();
        let x = [0.25, -0.5, 0.125];
        let problem = Problem {
            leaves: vec![Leaf {
                key: (3, [1, 2, 3]),
                sources: vec![x],
                charges: vec![-0.75; w],
                moments: Vec::new(),
                targets: vec![x],
            }],
            first: 0,
            rows: vec![vec![0]],
            kind,
            source_kind: SourceKind::Charges,
        };
        let initial: Vec<f64> = (0..problem.output_len(true))
            .map(|i| i as f64 - 1.5)
            .collect();
        let output = run(device, &problem, layout, true, Some(&initial));
        assert_same_bits(&format!("{kind:?}: a coincident pair"), &output, &initial);
        let empty = Problem {
            rows: vec![Vec::new()],
            ..problem.clone()
        };
        let output = run(device, &empty, layout, true, Some(&initial));
        assert_same_bits(&format!("{kind:?}: an empty row"), &output, &initial);
        let mut on = upload(device, &problem, &[], &initial);
        launch(device, &mut on, 0, kind, layout, true).unwrap();
        assert_same_bits(
            &format!("{kind:?}: no rows"),
            &download(device, &on),
            &initial,
        );
    }
    println!("  coincident pairs and empty calls: the output's bits unchanged");
}

/// The refusals: a cube of no units, a foreign buffer, stores of the wrong size; f32 runs (Helmholtz
/// CH7.7) and agrees with f64 on the same pair.
fn refusals(device: &mut Device) {
    let kind = HelmholtzP2pKind::Complex {
        k: [1.0, 0.0],
        charges: 1,
        vectors: 1,
    };
    let problem = Problem {
        leaves: vec![Leaf {
            key: (2, [1, 1, 1]),
            sources: vec![[0.5, 0.5, 0.5]],
            charges: vec![1.0],
            moments: Vec::new(),
            targets: vec![[0.0, 0.0, 0.0]],
        }],
        first: 0,
        rows: vec![vec![0]],
        kind,
        source_kind: SourceKind::Charges,
    };
    let mut on = upload(device, &problem, &problem.rows, &[0.0, 0.0]);
    let refused = launch(
        device,
        &mut on,
        0,
        kind,
        P2pLayout::Cube { units: 0 },
        false,
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "a cube of no units: {refused:?}"
    );
    // f32: the same call on f32 buffers.
    let index = |values: &[u32]| values.to_vec();
    let near = IndexView::upload(device, &index(&[0, 1]), &index(&[0]), 1).unwrap();
    let leaves = LeafCoordinates::upload(device, &[(2, [1, 1, 1])]).unwrap();
    let offsets = PointOffsets::upload(device, &[0, 1]).unwrap();
    let sources = device.upload(&[0.5f32, 0.5, 0.5, 1.0]).unwrap();
    let input = device.upload(&[0.0f32, 0.0, 0.0]).unwrap();
    let mut output = device.upload(&[0.0f32, 0.0]).unwrap();
    let inputs = HelmholtzP2pInputs {
        near: &near,
        first_leaf: 0,
        leaves: &leaves,
        source_offsets: &offsets,
        sources: sources.as_slice(),
        target_offsets: &offsets,
        target_input: input.as_slice(),
        kind,
        source_kind: SourceKind::Charges,
    };
    let layout = gpu_layouts(device)[0];
    // f32 (Helmholtz CH7.7, refused before it): the same pair in f32 runs and agrees with the f64
    // call within the contract's (32 + 12 |k̂| r) u of f32 relative to |q|/r.
    helmholtz_p2p(device, layout, false, &inputs, output.as_slice_mut()).unwrap();
    let mut narrow = [0.0f32; 2];
    device.download(output.as_slice(), &mut narrow).unwrap();
    let mut wide_on = upload(device, &problem, &problem.rows, &[0.0, 0.0]);
    launch(device, &mut wide_on, 0, kind, layout, false).unwrap();
    let wide = download(device, &wide_on);
    let r = 0.75f64.sqrt();
    let bound = (32.0 + 12.0 * r) * f64::from(f32::EPSILON) / r;
    for (a, b) in narrow.iter().zip(&wide) {
        assert!(
            (f64::from(*a) - b).abs() <= bound,
            "f32: {a} against f64's {b} (bound {bound:e})"
        );
    }
    // A foreign buffer: the output of another device.
    let mut other = Device::open(device.backend()).unwrap();
    let mut foreign = other.upload(&[0.0f64, 0.0]).unwrap();
    let inputs = HelmholtzP2pInputs {
        near: &on.near,
        first_leaf: 0,
        leaves: &on.leaves,
        source_offsets: &on.source_offsets,
        sources: on.sources.as_slice(),
        target_offsets: &on.target_offsets,
        target_input: on.target_input.as_slice(),
        kind,
        source_kind: SourceKind::Charges,
    };
    let refused = helmholtz_p2p(device, layout, false, &inputs, foreign.as_slice_mut());
    assert_eq!(refused, Err(KernelError::WrongDevice), "a foreign buffer");
    // Stores of the wrong size: a panic of the wrapper's precondition, before any launch.
    let mut short = device.upload(&[0.0f64]).unwrap();
    let wrong_kind = HelmholtzP2pKind::Complex {
        k: [1.0, 0.0],
        charges: 2,
        vectors: 1,
    };
    for (what, kind, gradients) in [
        ("the output", kind, false),
        ("the output with gradients", kind, true),
        ("the source store", wrong_kind, false),
    ] {
        let inputs = HelmholtzP2pInputs { kind, ..inputs };
        let launched = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let output = if what == "the source store" {
                on.output.as_slice_mut()
            } else {
                short.as_slice_mut()
            };
            helmholtz_p2p(device, layout, gradients, &inputs, output)
        }));
        assert!(launched.is_err(), "{what} of the wrong size: launched");
    }
    println!("  refused: a cube of no units, a foreign buffer, stores of the wrong size; f32 runs");
}

mod dipoles;

tests_on!(
    cuda: pair_terms,
    sums,
    invariance_and_layouts,
    several_vectors,
    coincident_and_empty,
    refusals,
);
