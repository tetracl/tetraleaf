//! The device P2P of the Helmholtz family with dipole sources (Helmholtz CH7.2b2) on the GPU
//! layouts the backend runs, in f64, potential only and with gradients: real and complex moments
//! on the complex path (real and complex k̂), real moments per column on Yukawa's path, dipoles
//! alone and with a charge at every point.
//!
//! Error measures (the contract of `docs/helmholtz/tasks/CH7.2b2.md`, stated before its runs):
//! - **pair terms**, against `tetraleaf_ref::helmholtz::p2p::{p2p_dipoles, p2p_dipoles_yukawa}` in
//!   f64: each part of φ̂ relative to |d| (1 + |k̂| r) e^{−Im(k̂) r}/r² within (32 + 12 |k̂| r) u_T,
//!   each part of each component of ĝ relative to |d| (1 + |k̂| r)² e^{−Im(k̂) r}/r³ within
//!   (176 + 12 |k̂| r) u_T (|d| the moment's Euclidean norm), over 2⁻¹⁰⁸ ≤ r² ≤ 2⁷ with
//!   Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512; the largest errors are printed at |k̂| r < 1 and per unit
//!   |k̂| r above;
//! - **sums**, against `direct_sum_dipoles` (`direct_sum_dipoles_yukawa`), plus `direct_sum` for
//!   the charges, in f64 on the inputs as the host maps them (ŷ = fl(ĉ + r̂ u_s), the moments
//!   r̂ d̂): per target and part within 1e-14 of the sum of its term magnitudes, or twice the
//!   reference's own error where that is larger (ĝ's magnitude the terms' bound
//!   |d| (|1 − ik̂r| + |k̂²r² − 3 + 3ik̂r|) e^{−Im(k̂) r}/r³, not the contract's normalisation: the
//!   record's deviation);
//! - **bits**: the order (charges and dipoles in one launch against, entry by entry, the charge
//!   launch and then the dipole launch), the entries of each row over two launches, repeated
//!   launches, the layouts against each other, Yukawa's column v against the one-column launch, a
//!   coincident pair, an empty call. On the CPU runtime on AArch64, where LLVM may split an
//!   explicit `fma` (`fma_may_split`; the crate's rule since Helmholtz CH7.5f), launches of
//!   different shapes are held to each other within `SPLIT_ULPS` u_T of the largest value
//!   (`assert_same_or_split`); a repeated launch stays bit for bit there, and every identity holds
//!   bit for bit on x86 and the GPUs.

use tetraleaf_kernels::helmholtz_p2p::{HelmholtzP2pInputs, HelmholtzP2pKind, helmholtz_p2p};
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::view::{IndexView, LeafCoordinates, PointOffsets};
use tetraleaf_kernels::{Device, KernelError, Precision, SourceKind};
use tetraleaf_ref::helmholtz::p2p::{
    direct_sum_dipoles, direct_sum_dipoles_yukawa, p2p_dipoles, p2p_dipoles_yukawa,
};

use super::{
    C, Leaf, Problem, SUM_TOLERANCE, U, Worst, assert_same_bits, charge, cube_charges,
    cube_columns, device_values, download, gpu_layouts, helmholtz_rows, kinds_at, launch,
    magnitudes, reference, run, uniform, upload, wavenumber,
};
use crate::common::{Draws, SplitMix64, assert_same_or_split, fma_may_split, tests_on};

/// The complex path's kinds at `k` with dipoles: real and complex moments, one vector.
fn complex_kinds(k: [f64; 2]) -> [HelmholtzP2pKind; 2] {
    [1, 2].map(|charges| HelmholtzP2pKind::Complex {
        k,
        charges,
        vectors: 1,
    })
}

/// The moment values of `n` points of path `kind`: 3w per point, each component `charge`'s law
/// (2⁻²⁰ ≤ |d| ≤ 1, a random sign, zero one time in 64).
fn moments(rng: &mut SplitMix64, kind: HelmholtzP2pKind, n: usize) -> Vec<f64> {
    (0..3 * kind.charge_columns() * n)
        .map(|_| charge(rng))
        .collect()
}

/// The cube's (Yukawa's column v's) moments of a run of moment values, as complex triples (Im 0
/// for real moments and on Yukawa's path).
fn cube_moments(kind: HelmholtzP2pKind, values: &[f64], v: usize) -> Vec<[C; 3]> {
    let w = kind.charge_columns();
    values
        .chunks_exact(3 * w)
        .map(|m| {
            std::array::from_fn(|a| match kind {
                HelmholtzP2pKind::Complex { charges: 2, .. } => C::new(m[2 * a], m[2 * a + 1]),
                HelmholtzP2pKind::Complex { .. } => C::new(m[a], 0.0),
                HelmholtzP2pKind::Yukawa { .. } => C::new(m[w * a + v], 0.0),
            })
        })
        .collect()
}

/// The reference's dipole term or sum of one target, in f64 (`compensated`: `direct_sum_dipoles`,
/// else `p2p_dipoles`; Yukawa's forms on the real parts).
fn reference_dipoles(
    kind: HelmholtzP2pKind,
    y: &[[f64; 3]],
    d: &[[C; 3]],
    x: [f64; 3],
    compensated: bool,
) -> (C, [C; 3]) {
    let zero = C::new(0.0, 0.0);
    let (mut phi, mut grad) = ([zero], [[zero; 3]]);
    match kind {
        HelmholtzP2pKind::Complex { k, .. } => {
            let k = C::new(k[0], k[1]);
            if compensated {
                direct_sum_dipoles(k, y, d, &[x], &mut phi, Some(&mut grad));
            } else {
                p2p_dipoles(k, y, d, &[x], &mut phi, Some(&mut grad));
            }
        }
        HelmholtzP2pKind::Yukawa { kappa, .. } => {
            let re: Vec<[f64; 3]> = d.iter().map(|d| d.map(|c| c.re)).collect();
            let (mut p, mut g) = ([0.0], [[0.0; 3]]);
            if compensated {
                direct_sum_dipoles_yukawa(kappa, y, &re, &[x], &mut p, Some(&mut g));
            } else {
                p2p_dipoles_yukawa(kappa, y, &re, &[x], &mut p, Some(&mut g));
            }
            phi[0] = C::new(p[0], 0.0);
            grad[0] = g[0].map(|g| C::new(g, 0.0));
        }
    }
    (phi[0], grad[0])
}

/// The charges' (if any) and the dipoles' reference of one target, added.
fn reference_total(
    kind: HelmholtzP2pKind,
    y: &[[f64; 3]],
    (q, d): (&[C], &[[C; 3]]),
    x: [f64; 3],
    compensated: bool,
) -> (C, [C; 3]) {
    let (pd, gd) = reference_dipoles(kind, y, d, x, compensated);
    if q.is_empty() {
        return (pd, gd);
    }
    let (pq, gq) = reference(kind, y, q, x, compensated);
    (pq + pd, std::array::from_fn(|k| gq[k] + gd[k]))
}

/// The Euclidean norm of a complex triple.
fn norm(d: &[C; 3]) -> f64 {
    d.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()
}

/// The dipole term magnitudes of a target over its sources (coincident pairs excluded): for φ̂
/// Σ |d| (1 + |k̂| r) e^{−Im(k̂) r}/r²; for ĝ the terms' bounds Σ |d| (|1 − ik̂r| +
/// |k̂²r² − 3 + 3ik̂r|) e^{−Im(k̂) r}/r³ (the measure of the assertion), and the plan's first reading
/// Σ |d| (1 + |k̂| r)² e^{−Im(k̂) r}/r³, the contract's normalisation, which is not a bound of the
/// term (up to 4 times smaller at |k̂| r → 0, where the term is d − 3 (d · w) w/r²; the record's
/// deviation).
fn dipole_magnitudes(k: C, y: &[[f64; 3]], d: &[[C; 3]], x: [f64; 3]) -> (f64, f64, f64) {
    let (mut mp, mut mg, mut mg_plan) = (0.0, 0.0, 0.0);
    for (y, d) in y.iter().zip(d) {
        let r = (0..3).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>().sqrt();
        if r == 0.0 {
            continue;
        }
        let e = norm(d) * (-k.im * r).exp();
        let kr = k.norm() * r;
        // a = ik̂r; |1 − a| and |3 (a − 1) − a²|.
        let a = C::new(-k.im * r, k.re * r);
        let one = C::new(1.0, 0.0);
        let c = (a - one) * 3.0 - a * a;
        mp += e * (1.0 + kr) / (r * r);
        mg += e * ((one - a).norm() + c.norm()) / (r * r * r);
        mg_plan += e * (1.0 + kr).powi(2) / (r * r * r);
    }
    (mp, mg, mg_plan)
}

/// FMM-shaped rows (`helmholtz_rows`) with moments at every point and `source_kind`.
fn dipole_rows(
    rng: &mut SplitMix64,
    tile: usize,
    kind: HelmholtzP2pKind,
    source_kind: SourceKind,
) -> Problem {
    let mut problem = helmholtz_rows(rng, tile, kind);
    for leaf in &mut problem.leaves {
        leaf.moments = moments(rng, kind, leaf.sources.len());
        if !source_kind.has_charges() {
            leaf.charges.clear();
        }
    }
    problem.source_kind = source_kind;
    problem
}

/// Pair terms: one source and one target per row (the leaf itself), r² log-uniform over 2⁻¹⁰⁸
/// … 2⁷, at CH7.2b1's grid of k̂ with 10 + 10i and 100 + 100i (θ ≈ Im(k̂) r, where cᵣ cancels),
/// real and complex moments (one moment in 64 zero), and Yukawa's path at κ̂ ∈ {10⁻³, 0.1, 10,
/// 100}; every term with Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512 within the contract.
fn pair_terms(device: &mut Device) {
    let count = 4096;
    let mut rng = SplitMix64::new(0x4e1_0101);
    let mut leaves = Vec::with_capacity(count);
    while leaves.len() < count {
        let scale = 2f64.powf(-(rng.below(40) as f64));
        let y: [f64; 3] = [0; 3].map(|_| scale * (2.0 * uniform(&mut rng) - 1.0));
        let mut dir: [f64; 3] = [0; 3].map(|_| 2.0 * uniform(&mut rng) - 1.0);
        let length = dir.iter().map(|v| v * v).sum::<f64>().sqrt();
        let len = 2f64.powf(-54.0 + 57.5 * uniform(&mut rng));
        dir = dir.map(|v| v / length * len);
        let x: [f64; 3] = std::array::from_fn(|k| y[k] + dir[k]);
        let r2: f64 = (0..3).map(|k| (x[k] - y[k]).powi(2)).sum();
        if !(2f64.powi(-108)..=2f64.powi(7)).contains(&r2) {
            continue;
        }
        // Re and Im of the three components (a whole zero moment one time in 64).
        let raw: Vec<f64> = if rng.below(64) == 0 {
            vec![0.0; 6]
        } else {
            (0..6).map(|_| charge(&mut rng)).collect()
        };
        leaves.push(Leaf {
            key: (0, [0; 3]),
            sources: vec![y],
            charges: Vec::new(),
            moments: raw,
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
    wavenumbers.extend([[0.0, 1e-3], [10.0, 10.0], [100.0, 100.0]]);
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
                            // Complex moments as they lie; real ones the real parts.
                            moments: if w == 2 {
                                l.moments.clone()
                            } else {
                                l.moments.iter().step_by(2).copied().collect()
                            },
                            ..l.clone()
                        })
                        .collect(),
                    first: 0,
                    rows: (0..count).map(|r| vec![r as u32]).collect(),
                    kind,
                    source_kind: SourceKind::Dipoles,
                };
                let output = run(device, &problem, layout, gradients, None);
                let kc = wavenumber(kind);
                for (r, leaf) in problem.leaves.iter().enumerate() {
                    let (x, y) = (leaf.targets[0], leaf.sources[0]);
                    let rr = (0..3).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>().sqrt();
                    if kc.re * rr > 1024.0 || kc.im * rr > 512.0 {
                        continue;
                    }
                    let d = cube_moments(kind, &leaf.moments, 0);
                    let (want_phi, want_grad) = reference_dipoles(kind, &[y], &d, x, false);
                    let (got_phi, got_grad) =
                        device_values(&problem, &output, r, cube_columns(kind)[0], gradients)[0];
                    let kr = kc.norm() * rr;
                    let decay = (-kc.im * rr).exp();
                    let dn = norm(&d[0]);
                    if dn == 0.0 {
                        assert!(
                            got_phi == C::new(0.0, 0.0)
                                && got_grad.iter().all(|g| *g == C::new(0.0, 0.0)),
                            "{layout}: d = 0 gives a nonzero term"
                        );
                        continue;
                    }
                    let scale_phi = dn * (1.0 + kr) * decay / (rr * rr);
                    let scale_grad = dn * (1.0 + kr).powi(2) * decay / (rr * rr * rr);
                    let bound_phi = 32.0 + 12.0 * kr;
                    let bound_grad = 176.0 + 12.0 * kr;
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
                assert!(
                    checked - before >= count / 4,
                    "{layout}, {kind:?}: only {} terms in the domain",
                    checked - before
                );
            }
        }
        println!(
            "  {layout}, gradients {gradients}: {checked} dipole terms; |k̂| r < 1: φ̂ {:.2} u_T, ĝ {:.2} u_T (bounds 32, \
             176); per unit |k̂| r: φ̂ {:.2}, ĝ {:.2} (bound 12); worst over bound φ̂ {:.3}, ĝ {:.3}",
            worst.small[0],
            worst.small[1],
            worst.per_kr[0],
            worst.per_kr[1],
            worst.ratio[0],
            worst.ratio[1]
        );
        assert!(
            worst.ratio[0] <= 1.0 && worst.ratio[1] <= 1.0,
            "{layout}: the dipole terms outside the contract: {worst:?}"
        );
    }
}

/// Sums: FMM-shaped rows at k̂ = 0.1, 1, 10 + i and i (real and complex moments) and Yukawa's path
/// at κ̂ = 1 with two columns, dipoles alone and with charges, against the compensated sums.
fn sums(device: &mut Device) {
    let mut kinds = Vec::new();
    for k in [[0.1, 0.0], [1.0, 0.0], [10.0, 1.0], [0.0, 1.0]] {
        kinds.extend(complex_kinds(k));
    }
    kinds.push(HelmholtzP2pKind::Yukawa {
        kappa: 1.0,
        columns: 2,
    });
    for (layout, gradients) in gpu_layouts(device)
        .into_iter()
        .flat_map(|layout| [(layout, false), (layout, true)])
    {
        let tile = layout.tile(device.info(), Precision::F64);
        let (mut ep, mut eg, mut eg_plan) = (0.0f64, 0.0f64, 0.0f64);
        for (case, &kind) in kinds.iter().enumerate() {
            for (s, source_kind) in [SourceKind::Dipoles, SourceKind::ChargesAndDipoles]
                .into_iter()
                .enumerate()
            {
                let seed = 0x4e1_0102 ^ (tile as u64) << 8 ^ (case as u64) << 1 ^ s as u64;
                let mut rng = SplitMix64::new(seed);
                let problem = dipole_rows(&mut rng, tile, kind, source_kind);
                let output = run(device, &problem, layout, gradients, None);
                let k = wavenumber(kind);
                for r in 0..problem.rows.len() {
                    let j = problem.first + r;
                    let (y, charge_rows) = problem.row_sources(r);
                    let moment_rows = problem.row_moments(r);
                    for (v, columns) in cube_columns(kind).into_iter().enumerate() {
                        let q = if source_kind.has_charges() {
                            cube_charges(kind, &charge_rows, v)
                        } else {
                            Vec::new()
                        };
                        let d = cube_moments(kind, &moment_rows, v);
                        let got = device_values(&problem, &output, j, columns, gradients);
                        for (i, &x) in problem.leaves[j].targets.iter().enumerate() {
                            let (want_phi, want_grad) =
                                reference_total(kind, &y, (&q, &d), x, true);
                            let (ref_phi, ref_grad) = reference_total(kind, &y, (&q, &d), x, false);
                            let (mut mp, mut mg, mut mg_plan) = dipole_magnitudes(k, &y, &d, x);
                            if !q.is_empty() {
                                let (cp, cg) = magnitudes(k, &y, &q, x);
                                mp += cp;
                                mg += cg;
                                mg_plan += cg;
                            }
                            let (got_phi, got_grad) = got[i];
                            let parts = |a: C, b: C| [(a.re - b.re).abs(), (a.im - b.im).abs()];
                            for (e, e_ref) in parts(got_phi, want_phi)
                                .into_iter()
                                .zip(parts(ref_phi, want_phi))
                            {
                                let allowed = (SUM_TOLERANCE * mp).max(2.0 * e_ref);
                                assert!(
                                    e <= allowed,
                                    "{layout}, {kind:?}, {source_kind}: row {r} target {i} φ̂ error {e:e} > \
                                     {allowed:e}"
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
                                        "{layout}, {kind:?}, {source_kind}: row {r} target {i} ĝ error {e:e} > \
                                         {allowed:e}"
                                    );
                                    eg = eg.max(if mg > 0.0 { e / mg } else { 0.0 });
                                    eg_plan =
                                        eg_plan.max(if mg_plan > 0.0 { e / mg_plan } else { 0.0 });
                                }
                            }
                        }
                    }
                }
            }
        }
        println!(
            "  {layout}, gradients {gradients}: {} paths × dipoles, charges+dipoles; worst relative to the term magnitudes \
             φ̂ {ep:.2e}, ĝ {eg:.2e} (bound {SUM_TOLERANCE:e} or twice the reference's); ĝ relative to the plan's \
             first reading {eg_plan:.2e}",
            kinds.len()
        );
    }
}

/// The kinds of the bit tests: the complex path damped and undamped (real and complex moments),
/// Yukawa's path with two columns.
fn bit_kinds() -> Vec<HelmholtzP2pKind> {
    let mut kinds: Vec<HelmholtzP2pKind> = complex_kinds([10.0, 1.0]).into();
    kinds.extend(complex_kinds([10.0, 0.0]));
    kinds.push(HelmholtzP2pKind::Yukawa {
        kappa: 3.0,
        columns: 2,
    });
    kinds
}

/// The order: charges and dipoles in one launch equal, entry by entry, the charge launch (CH7.2b1's
/// kernel) of the entry and then the dipole launch of it, from random initial outputs.
fn order(device: &mut Device) {
    let layouts = gpu_layouts(device);
    let split = fma_may_split(device.backend());
    for (case, kind) in bit_kinds().into_iter().enumerate() {
        let mut rng = SplitMix64::new(0x4e1_0103 ^ case as u64);
        let tile = layouts[0].tile(device.info(), Precision::F64);
        let problem = dipole_rows(&mut rng, tile, kind, SourceKind::ChargesAndDipoles);
        let charges = Problem {
            source_kind: SourceKind::Charges,
            ..problem.clone()
        };
        let dipoles = Problem {
            source_kind: SourceKind::Dipoles,
            ..problem.clone()
        };
        let longest = problem.rows.iter().map(Vec::len).max().unwrap_or(0);
        let mut differ = 0usize;
        for gradients in [false, true] {
            let initial: Vec<f64> = (0..problem.output_len(gradients))
                .map(|_| charge(&mut rng))
                .collect();
            for &layout in &layouts {
                let both = run(device, &problem, layout, gradients, Some(&initial));
                let mut out = initial.clone();
                for e in 0..longest {
                    let entry: Vec<Vec<u32>> = problem
                        .rows
                        .iter()
                        .map(|row| row.get(e).map(|&j| vec![j]).unwrap_or_default())
                        .collect();
                    for part in [&charges, &dipoles] {
                        let mut on = upload(device, part, &entry, &out);
                        launch(device, &mut on, problem.first, kind, layout, gradients).unwrap();
                        out = download(device, &on);
                    }
                }
                differ += assert_same_or_split(
                    split,
                    &format!(
                        "{layout}, {kind:?}, gradients {gradients}: charges and dipoles against the charges and then \
                         the moments of each entry"
                    ),
                    &out,
                    &both,
                );
            }
        }
        println!(
            "  {kind:?}: charges then moments per entry, every layout: {differ} values not bit for bit{}",
            if split {
                " (within SPLIT_ULPS: fma may split)"
            } else {
                ""
            }
        );
    }
}

/// Bits: each row's entries over two launches, a repeated launch and the layouts against each
/// other, dipoles alone and with charges, from random initial outputs; Yukawa's column v of a
/// two-column launch against the one-column launch on column v.
fn invariance_and_layouts(device: &mut Device) {
    let layouts = gpu_layouts(device);
    let split = fma_may_split(device.backend());
    for (case, kind) in bit_kinds().into_iter().enumerate() {
        let mut differ = 0usize;
        for source_kind in [SourceKind::Dipoles, SourceKind::ChargesAndDipoles] {
            let mut rng =
                SplitMix64::new(0x4e1_0104 ^ (case as u64) << 1 ^ source_kind.has_charges() as u64);
            let tile = layouts[0].tile(device.info(), Precision::F64);
            let problem = dipole_rows(&mut rng, tile, kind, source_kind);
            for gradients in [false, true] {
                let initial: Vec<f64> = (0..problem.output_len(gradients))
                    .map(|_| charge(&mut rng))
                    .collect();
                let mut first: Option<Vec<f64>> = None;
                for &layout in &layouts {
                    let what = format!("{layout}, {kind:?}, {source_kind}, gradients {gradients}");
                    let whole = run(device, &problem, layout, gradients, Some(&initial));
                    let again = run(device, &problem, layout, gradients, Some(&initial));
                    assert_same_bits(&format!("{what}: repeated"), &again, &whole);
                    let half = |head: bool| -> Vec<Vec<u32>> {
                        problem
                            .rows
                            .iter()
                            .map(|r| {
                                let (a, b) = r.split_at(r.len() / 2);
                                if head { a.to_vec() } else { b.to_vec() }
                            })
                            .collect()
                    };
                    let mut on = upload(device, &problem, &half(true), &initial);
                    launch(device, &mut on, problem.first, kind, layout, gradients).unwrap();
                    let between = download(device, &on);
                    let mut on = upload(device, &problem, &half(false), &between);
                    launch(device, &mut on, problem.first, kind, layout, gradients).unwrap();
                    differ += assert_same_or_split(
                        split,
                        &format!("{what}: split rows"),
                        &download(device, &on),
                        &whole,
                    );
                    match &first {
                        None => first = Some(whole),
                        Some(want) => {
                            differ += assert_same_or_split(
                                split,
                                &format!("{what} against {}", layouts[0]),
                                &whole,
                                want,
                            );
                        }
                    }
                }
            }
            if let HelmholtzP2pKind::Yukawa { kappa, columns } = kind {
                let layout = layouts[0];
                let all = run(device, &problem, layout, true, None);
                let one_kind = HelmholtzP2pKind::Yukawa { kappa, columns: 1 };
                for v in 0..columns {
                    let single = Problem {
                        leaves: problem
                            .leaves
                            .iter()
                            .map(|l| Leaf {
                                charges: l.charges.chunks_exact(columns).map(|q| q[v]).collect(),
                                moments: l.moments.chunks_exact(columns).map(|m| m[v]).collect(),
                                ..l.clone()
                            })
                            .collect(),
                        kind: one_kind,
                        ..problem.clone()
                    };
                    let one = run(device, &single, layout, true, None);
                    for j in 0..problem.leaves.len() {
                        let values = |values: Vec<(C, [C; 3])>| -> Vec<f64> {
                            values
                                .iter()
                                .flat_map(|(p, g)| {
                                    std::iter::once(p.re).chain(g.iter().map(|c| c.re))
                                })
                                .collect()
                        };
                        differ += assert_same_or_split(
                            split,
                            &format!("{kind:?}, {source_kind}: column {v} of leaf {j}"),
                            &values(device_values(&problem, &all, j, (v, None), true)),
                            &values(device_values(&single, &one, j, (0, None), true)),
                        );
                    }
                }
            }
        }
        println!(
            "  {kind:?}: repeated bit for bit; split, every layout (and every column): {differ} values not bit for \
             bit{}",
            if split {
                " (within SPLIT_ULPS: fma may split)"
            } else {
                ""
            }
        );
    }
}

/// A coincident pair (the target at its leaf's only source, with a charge and a moment) and a
/// call without rows or entries leave the output's bits as they were.
fn coincident_and_empty(device: &mut Device) {
    let layout = gpu_layouts(device)[0];
    for kind in bit_kinds() {
        for source_kind in [SourceKind::Dipoles, SourceKind::ChargesAndDipoles] {
            let w = kind.charge_columns();
            let x = [0.25, -0.5, 0.125];
            let problem = Problem {
                leaves: vec![Leaf {
                    key: (3, [1, 2, 3]),
                    sources: vec![x],
                    charges: vec![-0.75; w],
                    moments: (0..3 * w).map(|i| 0.5 - i as f64).collect(),
                    targets: vec![x],
                }],
                first: 0,
                rows: vec![vec![0]],
                kind,
                source_kind,
            };
            let initial: Vec<f64> = (0..problem.output_len(true))
                .map(|i| i as f64 - 1.5)
                .collect();
            let what = format!("{kind:?}, {source_kind}");
            let output = run(device, &problem, layout, true, Some(&initial));
            assert_same_bits(&format!("{what}: a coincident pair"), &output, &initial);
            let empty = Problem {
                rows: vec![Vec::new()],
                ..problem.clone()
            };
            let output = run(device, &empty, layout, true, Some(&initial));
            assert_same_bits(&format!("{what}: an empty row"), &output, &initial);
            let mut on = upload(device, &problem, &[], &initial);
            launch(device, &mut on, 0, kind, layout, true).unwrap();
            assert_same_bits(
                &format!("{what}: no rows"),
                &download(device, &on),
                &initial,
            );
        }
    }
    println!("  coincident pairs and empty calls with moments: the output's bits unchanged");
}

/// The refusals with dipoles: f32, the CPU layout, a source store of the wrong size for the
/// source kind, more than one vector on the complex path.
fn refusals(device: &mut Device) {
    let kind = HelmholtzP2pKind::Complex {
        k: [1.0, 0.5],
        charges: 2,
        vectors: 1,
    };
    let problem = Problem {
        leaves: vec![Leaf {
            key: (2, [1, 1, 1]),
            sources: vec![[0.5, 0.5, 0.5]],
            charges: vec![1.0, -0.5],
            moments: vec![0.25; 6],
            targets: vec![[0.0, 0.0, 0.0]],
        }],
        first: 0,
        rows: vec![vec![0]],
        kind,
        source_kind: SourceKind::ChargesAndDipoles,
    };
    let mut on = upload(device, &problem, &problem.rows, &[0.0, 0.0]);
    let refused = launch(
        device,
        &mut on,
        0,
        kind,
        P2pLayout::Cpu { vector_bits: 128 },
        false,
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "the CPU layout with dipoles: {refused:?}"
    );
    let layout = gpu_layouts(device)[0];
    // f32: the same call on f32 buffers (3 + 2 + 6 values per source point).
    let near = IndexView::upload(device, &[0, 1], &[0], 1).unwrap();
    let leaves = LeafCoordinates::upload(device, &[(2, [1, 1, 1])]).unwrap();
    let offsets = PointOffsets::upload(device, &[0, 1]).unwrap();
    let sources = device
        .upload(&[
            0.5f32, 0.5, 0.5, 1.0, -0.5, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25,
        ])
        .unwrap();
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
        source_kind: SourceKind::ChargesAndDipoles,
    };
    let refused = helmholtz_p2p(device, layout, false, &inputs, output.as_slice_mut());
    assert!(
        matches!(refused, Err(KernelError::UnsupportedPrecision { .. })),
        "f32 with dipoles: {refused:?}"
    );
    // A store of the wrong size for the source kind, and two vectors with dipoles: panics of the
    // wrapper's preconditions, before any launch.
    let two = HelmholtzP2pKind::Complex {
        k: [1.0, 0.5],
        charges: 1,
        vectors: 2,
    };
    for (what, kind, source_kind, message) in [
        (
            "dipoles alone on a store with charges",
            kind,
            SourceKind::Dipoles,
            "holds 9 values per point",
        ),
        (
            "charges alone on a store with dipoles",
            kind,
            SourceKind::Charges,
            "holds 5 values per point",
        ),
        (
            "two vectors with dipoles",
            two,
            SourceKind::ChargesAndDipoles,
            "dipoles carry one set of strengths",
        ),
    ] {
        let inputs = HelmholtzP2pInputs {
            near: &on.near,
            first_leaf: 0,
            leaves: &on.leaves,
            source_offsets: &on.source_offsets,
            sources: on.sources.as_slice(),
            target_offsets: &on.target_offsets,
            target_input: on.target_input.as_slice(),
            kind,
            source_kind,
        };
        // The two-vector call gets an output of its size, so that only the vectors refuse it.
        let mut wide = device.upload(&[0.0f64; 4]).unwrap();
        let launched = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let output = if kind == two {
                wide.as_slice_mut()
            } else {
                on.output.as_slice_mut()
            };
            helmholtz_p2p(device, layout, false, &inputs, output)
        }));
        let payload = launched.expect_err(&format!("{what}: launched"));
        let text = payload
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| payload.downcast_ref::<&str>().copied())
            .unwrap_or("");
        assert!(text.contains(message), "{what}: another panic: {text}");
    }
    // A cube layout whose tile fits Laplace's 6 arrays but not the dipole kernel's 9, where the
    // device has one: refused with dipoles.
    let info = device.info().clone();
    let units = (1..=info.max_units_per_cube).find(|&u| {
        let tile = |arrays: usize| arrays * u as usize * size_of::<f64>();
        tile(6) <= info.max_shared_memory && tile(9) > info.max_shared_memory
    });
    match units {
        Some(units) => {
            let refused = launch(
                device,
                &mut on,
                0,
                problem.kind,
                P2pLayout::Cube { units },
                false,
            );
            assert!(
                matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
                "a cube of {units} units with dipole tiles: {refused:?}"
            );
            println!(
                "  refused: a cube of {units} units, whose dipole tiles exceed the shared memory"
            );
        }
        None => println!(
            "  the shared-memory refusal is not reachable here: {} B of shared memory, at most {} units per cube",
            info.max_shared_memory, info.max_units_per_cube
        ),
    }
    println!("  refused with dipoles: the CPU layout, f32, stores of the wrong size, two vectors");
}

tests_on!(
    cpu: pair_terms,
    sums,
    order,
    invariance_and_layouts,
    coincident_and_empty,
    refusals,
);
tests_on!(
    cuda: pair_terms,
    sums,
    order,
    invariance_and_layouts,
    coincident_and_empty,
    refusals,
);
