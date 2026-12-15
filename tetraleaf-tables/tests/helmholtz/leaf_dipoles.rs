//! The batched dipole P2M and P2L of a leaf (Helmholtz CH9.0c3, `tetraleaf_tables::helmholtz::leaf`'s
//! `LeafDipoles`) against `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their Yukawa
//! forms, their trusted path.
//!
//! Error measure: per coefficient, |ΔM̂ₙᵐ| over the contract of the module documentation
//! (`helmholtz::leaf::dipoles`), C u wₙ Σⱼ |wⱼ| |dⱼ| (|k| ((Sₙ + 3 + |xⱼ|) |fₙ′| + |xⱼ| |fₙ|) + (Sₙ′ + |xⱼ|) tⱼₙ),
//! formed in f64 from the reference's radial functions, C = [`C`]; in f32 against the f64 reference on
//! the f32 inputs, u = 2⁻²⁴, plus the flushed values' bound. The worst ratio is printed. Bit
//! identities (real moments, Yukawa's columns, accumulation, the scratch) by `to_bits`.

use tetraleaf_math::radial::{bessel_j, hankel_h, modified_i, modified_k};
use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf};
use tetraleaf_tables::helmholtz::leaf::{DipoleScratch, LeafDipoles, LeafMoments};

use super::leaf::{C, Lcg, points};

/// P2M or P2L.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    P2m,
    P2l,
}

/// P2L's sources: uniform directions at radii in [1.5, 3] of the box's half-width 1.
fn outside(n: usize, seed: u64) -> Vec<[f64; 3]> {
    let mut rng = Lcg(seed ^ 0x51ed_27a3);
    (0..n)
        .map(|_| {
            loop {
                let x = [rng.next(), rng.next(), rng.next()];
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r > 0.1 && r <= 1.0 {
                    let radius = 2.25 + 0.75 * rng.next();
                    break x.map(|c| c * radius / r);
                }
            }
        })
        .collect()
}

/// Moments, point-major: 3 values per point, or 6 (Re, Im per component) if `complex`.
fn moments(n: usize, complex: bool, seed: u64) -> Vec<f64> {
    let mut rng = Lcg(seed ^ 0x2545_f491);
    (0..n * if complex { 6 } else { 3 })
        .map(|_| rng.next())
        .collect()
}

/// The moment of point j as complex components (Im d = 0 for real moments).
fn moment(values: &[f64], complex: bool, j: usize) -> [Complex<f64>; 3] {
    let c = if complex { 2 } else { 1 };
    core::array::from_fn(|a| {
        let at = 3 * c * j + c * a;
        Complex::new(values[at], if complex { values[at + 1] } else { 0.0 })
    })
}

/// The reference's expansion, two planes: the complex operator, or on Yukawa the real operator on
/// Re d into plane 0 and on Im d into plane 1.
fn reference(
    op: Op,
    p: usize,
    k: Complex<f64>,
    points: &[[f64; 3]],
    values: &[f64],
    complex: bool,
) -> Vec<f64> {
    let level = Level::new(k, 1.0);
    let frame = Frame::new([0.0; 3], 1.0);
    let mut ws = Workspace::new(p);
    let len = Layout::new(p).len();
    let mut out = vec![0.0; 2 * len];
    let d: Vec<[Complex<f64>; 3]> = (0..points.len())
        .map(|j| moment(values, complex, j))
        .collect();
    if level.is_yukawa() {
        let (re, im) = out.split_at_mut(len);
        for (part, plane) in [re, im].into_iter().enumerate() {
            let column: Vec<[f64; 3]> = d
                .iter()
                .map(|m| m.map(|c| if part == 0 { c.re } else { c.im }))
                .collect();
            match op {
                Op::P2m => {
                    leaf::p2m_dipoles_yukawa(p, &level, &frame, points, &column, &mut ws, plane)
                }
                Op::P2l => {
                    leaf::p2l_dipoles_yukawa(p, &level, &frame, points, &column, &mut ws, plane)
                }
            }
        }
    } else {
        match op {
            Op::P2m => leaf::p2m_dipoles(p, &level, &frame, points, &d, &mut ws, &mut out),
            Op::P2l => leaf::p2l_dipoles(p, &level, &frame, points, &d, &mut ws, &mut out),
        }
    }
    out
}

/// Per degree the contract's sum without C u wₙ, for N points (module documentation).
fn contract(
    op: Op,
    p: usize,
    k: Complex<f64>,
    points: &[[f64; 3]],
    values: &[f64],
    complex: bool,
) -> Vec<f64> {
    let level = Level::new(k, 1.0);
    let yukawa = level.is_yukawa();
    let (s, beta) = (level.scale(), level.damping());
    let kappa = k.im;
    let kf = if yukawa { kappa } else { k.norm() };
    let n_points = points.len() as f64;
    let mut f = vec![Complex::new(0.0, 0.0); p + 1];
    let mut fd = vec![Complex::new(0.0, 0.0); p + 1];
    let (mut fr, mut fdr) = (vec![0.0; p + 1], vec![0.0; p + 1]);
    let mut sums = vec![0.0; p + 1];
    for (j, y) in points.iter().enumerate() {
        let rho = y[0].hypot(y[1]).hypot(y[2]);
        let (magnitude, derivative): (Vec<f64>, Vec<f64>) = match (op, yukawa) {
            (Op::P2m, false) => {
                bessel_j(k * rho, s, &mut f, Some(&mut fd));
                (
                    f.iter().map(|c| c.norm()).collect(),
                    fd.iter().map(|c| c.norm()).collect(),
                )
            }
            (Op::P2l, false) => {
                hankel_h(k * rho, s, &mut f, Some(&mut fd));
                (
                    f.iter().map(|c| c.norm()).collect(),
                    fd.iter().map(|c| c.norm()).collect(),
                )
            }
            (Op::P2m, true) => {
                modified_i(kappa * rho, s, &mut fr, Some(&mut fdr));
                (fr.clone(), fdr.iter().map(|c| c.abs()).collect())
            }
            (Op::P2l, true) => {
                modified_k(kappa * rho, s, &mut fr, Some(&mut fdr));
                (
                    fr.iter().map(|c| c.abs()).collect(),
                    fdr.iter().map(|c| c.abs()).collect(),
                )
            }
        };
        let w = match op {
            Op::P2m => (k.im * rho - beta).exp(),
            Op::P2l => 4.0 * core::f64::consts::PI * k.norm() * (beta - k.im * rho).exp(),
        };
        let d: f64 = moment(values, complex, j).iter().map(|c| c.norm()).sum();
        let x = kf * rho;
        for n in 0..=p {
            let t = if rho > 0.0 {
                magnitude[n] / rho
            } else if n == 1 {
                kf / (3.0 * s)
            } else {
                0.0
            };
            let size = ((n + 1) * (n + 1)) as f64 + n_points;
            let size_d = ((n + 1).pow(3) + n * (n + 1)) as f64 + n_points;
            sums[n] += w
                * d
                * (kf * ((size + 3.0 + x) * derivative[n] + x * magnitude[n]) + (size_d + x) * t);
        }
    }
    sums
}

/// The kernel at precision T on the inputs rounded to T, its expansion in f64, and its planes.
fn kernel<T: RealScalar>(
    op: Op,
    p: usize,
    k: Complex<f64>,
    points: &[[f64; 3]],
    values: &[f64],
    complex: bool,
) -> (Vec<f64>, usize) {
    let level = Level::new(Complex::new(T::from_f64(k.re), T::from_f64(k.im)), T::one());
    let pts: Vec<[T; 3]> = points.iter().map(|x| x.map(T::from_f64)).collect();
    let d: Vec<T> = values.iter().map(|&v| T::from_f64(v)).collect();
    let planes = match op {
        Op::P2m => LeafDipoles::p2m_planes(&level, complex),
        Op::P2l => LeafDipoles::p2l_planes(&level, complex),
    };
    let mut out = vec![T::zero(); planes * Layout::new(p).len()];
    let moments = LeafMoments {
        values: &d,
        complex,
    };
    let (kernel, mut scratch) = (LeafDipoles::new(p), DipoleScratch::new(p));
    match op {
        Op::P2m => kernel.p2m(p, &level, &pts, moments, &mut scratch, &mut out),
        Op::P2l => kernel.p2l(p, &level, &pts, moments, &mut scratch, &mut out),
    }
    (out.iter().map(|&x| x.to_f64()).collect(), planes)
}

/// Rounds a leaf's inputs to f32 and back, so that the f64 reference sees the f32 kernel's.
fn to_f32(
    points: &[[f64; 3]],
    values: &[f64],
    k: Complex<f64>,
) -> (Vec<[f64; 3]>, Vec<f64>, Complex<f64>) {
    let round = |x: f64| x as f32 as f64;
    (
        points.iter().map(|x| x.map(round)).collect(),
        values.iter().map(|&v| round(v)).collect(),
        Complex::new(round(k.re), round(k.im)),
    )
}

/// The worst ratio of the error to the contract over every coefficient of one leaf (in units of C).
#[allow(clippy::too_many_arguments)]
fn worst<T: RealScalar>(
    op: Op,
    p: usize,
    k: Complex<f64>,
    points: &[[f64; 3]],
    values: &[f64],
    complex: bool,
    u: f64,
    floor: f64,
) -> f64 {
    let (got, planes) = kernel::<T>(op, p, k, points, values, complex);
    let want = reference(op, p, k, points, values, complex);
    let sums = contract(op, p, k, points, values, complex);
    let layout = Layout::new(p);
    let len = layout.len();
    if planes == 1 {
        assert!(
            want[len..].iter().all(|&x| x == 0.0),
            "{op:?}: the reference's second plane is not zero with one plane"
        );
    }
    let mut ratio: f64 = 0.0;
    for plane in 0..planes {
        for i in 0..len {
            let (n, _) = layout.nm(i);
            let (a, b) = (got[plane * len + i], want[plane * len + i]);
            assert!(
                a.is_finite(),
                "{op:?}, p = {p}, k = {k}: coefficient {i} not finite"
            );
            let norm = ((2 * n + 1) as f64 / (4.0 * core::f64::consts::PI)).sqrt();
            let bound = C * u * norm * sums[n] + floor * norm * sums[n] + f64::MIN_POSITIVE;
            assert!(
                (a - b).abs() <= bound,
                "{op:?}, p = {p}, k = {k}, N = {}, complex {complex}, plane {plane}, (n, i) = ({n}, {i}): \
                 {a:e} against {b:e}, bound {bound:e}",
                points.len()
            );
            ratio = ratio.max((a - b).abs() / bound * C);
        }
    }
    ratio
}

/// The charges' wavenumbers (`leaf.rs`' `KS`) and Yukawa's κ (`leaf_yukawa.rs`' `KAPPAS`, to 250).
const KS: [(f64, f64); 11] = [
    (0.3, 0.0),
    (4.0, 0.0),
    (16.0, 0.0),
    (4.0, 0.5),
    (16.0, 2.0),
    (1e-6, 0.0),
    (0.0, 1e-6),
    (0.0, 0.3),
    (0.0, 4.0),
    (0.0, 16.0),
    (0.0, 60.0),
];

fn leaf_points(op: Op, n: usize, seed: u64) -> Vec<[f64; 3]> {
    match op {
        Op::P2m => points(n, seed),
        Op::P2l => outside(n, seed),
    }
}

#[test]
fn dipoles_within_the_contract_in_f64() {
    for op in [Op::P2m, Op::P2l] {
        let mut most: f64 = 0.0;
        for (seed, &p) in [0usize, 1, 2, 5, 8, 17, 26, 45].iter().enumerate() {
            for &(re, im) in &KS {
                let k = Complex::new(re, im);
                for &n in &[1usize, 5, 16, 17, 40, 200] {
                    if p >= 26 && n == 200 {
                        continue;
                    }
                    for complex in [true, false] {
                        let s = (seed * 1000 + n) as u64;
                        let r = worst::<f64>(
                            op,
                            p,
                            k,
                            &leaf_points(op, n, s),
                            &moments(n, complex, s + 7),
                            complex,
                            f64::EPSILON / 2.0,
                            0.0,
                        );
                        most = most.max(r);
                    }
                }
            }
        }
        println!("{op:?} f64: the worst error over the contract without C: {most:.3}");
    }
}

#[test]
fn yukawa_dipoles_at_a_large_kappa() {
    let mut most: f64 = 0.0;
    for op in [Op::P2m, Op::P2l] {
        for &p in &[8usize, 26, 45] {
            for complex in [true, false] {
                let s = p as u64 + 3;
                let r = worst::<f64>(
                    op,
                    p,
                    Complex::new(0.0, 250.0),
                    &leaf_points(op, 40, s),
                    &moments(40, complex, s),
                    complex,
                    f64::EPSILON / 2.0,
                    0.0,
                );
                most = most.max(r);
            }
        }
    }
    println!("Yukawa at κa = 250: the worst error over the contract without C: {most:.3}");
}

#[test]
fn dipoles_within_the_contract_in_f32() {
    for op in [Op::P2m, Op::P2l] {
        let mut most: f64 = 0.0;
        for (seed, &p) in [0usize, 2, 8, 17].iter().enumerate() {
            for &(re, im) in &KS[..10] {
                for &n in &[1usize, 16, 40] {
                    for complex in [true, false] {
                        let s = (seed * 1000 + n + 1) as u64;
                        let (pts, d, k) = to_f32(
                            &leaf_points(op, n, s),
                            &moments(n, complex, s),
                            Complex::new(re, im),
                        );
                        // The flushed values: harmonics below 2⁻⁵⁷ of a term, radial functions and the
                        // factor below 2⁻¹⁰⁰ (module documentation, `LeafP2m`'s).
                        let floor = 2f64.powi(-57) + 2f64.powi(-100);
                        let r = worst::<f32>(
                            op,
                            p,
                            k,
                            &pts,
                            &d,
                            complex,
                            f32::EPSILON as f64 / 2.0,
                            floor,
                        );
                        most = most.max(r);
                    }
                }
            }
        }
        println!("{op:?} f32: the worst error over the contract without C: {most:.3}");
    }
}

/// The kernel's raw expansion at precision f64, for the bit identities.
fn raw(
    op: Op,
    p: usize,
    k: Complex<f64>,
    points: &[[f64; 3]],
    values: &[f64],
    complex: bool,
    out: &mut [f64],
) {
    let level = Level::new(k, 1.0);
    let moments = LeafMoments { values, complex };
    let (kernel, mut scratch) = (LeafDipoles::new(p), DipoleScratch::new(p));
    match op {
        Op::P2m => kernel.p2m(p, &level, points, moments, &mut scratch, out),
        Op::P2l => kernel.p2l(p, &level, points, moments, &mut scratch, out),
    }
}

fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn real_moments_are_complex_ones_real_plane() {
    let (p, n) = (12, 37);
    let pts = points(n, 4);
    let real = moments(n, false, 5);
    let as_complex: Vec<f64> = real.iter().flat_map(|&d| [d, 0.0]).collect();
    let len = Layout::new(p).len();
    // P2M at real k: one plane against the complex moments' real plane.
    for k in [Complex::new(3.0, 0.0), Complex::new(0.0, 3.0)] {
        let mut one = vec![0.0; len];
        raw(Op::P2m, p, k, &pts, &real, false, &mut one);
        let mut two = vec![0.0; 2 * len];
        raw(Op::P2m, p, k, &pts, &as_complex, true, &mut two);
        assert_eq!(bits(&one), bits(&two[..len]), "k = {k}");
        assert!(
            two[len..].iter().all(|&x| x == 0.0),
            "k = {k}: the second plane"
        );
    }
    // P2L and complex k: two planes either way, the same bits.
    let outer = outside(n, 4);
    for (op, k, at) in [
        (Op::P2l, Complex::new(3.0, 0.0), &outer),
        (Op::P2m, Complex::new(3.0, 0.5), &pts),
        (Op::P2l, Complex::new(3.0, 0.5), &outer),
    ] {
        let (mut a, mut b) = (vec![0.0; 2 * len], vec![0.0; 2 * len]);
        raw(op, p, k, at, &real, false, &mut a);
        raw(op, p, k, at, &as_complex, true, &mut b);
        assert_eq!(bits(&a), bits(&b), "{op:?}, k = {k}");
    }
}

#[test]
fn yukawa_columns_are_the_real_kernel_on_re_and_im() {
    let (p, n) = (10, 21);
    let len = Layout::new(p).len();
    let complex = moments(n, true, 9);
    let column = |part: usize| -> Vec<f64> { complex.chunks(2).map(|c| c[part]).collect() };
    for (op, at) in [(Op::P2m, points(n, 8)), (Op::P2l, outside(n, 8))] {
        let k = Complex::new(0.0, 5.0);
        let mut two = vec![0.0; 2 * len];
        raw(op, p, k, &at, &complex, true, &mut two);
        for part in 0..2 {
            let mut one = vec![0.0; len];
            raw(op, p, k, &at, &column(part), false, &mut one);
            assert_eq!(
                bits(&one),
                bits(&two[part * len..(part + 1) * len]),
                "{op:?}, part {part}"
            );
        }
    }
}

#[test]
fn dipoles_accumulate_and_ignore_the_scratch() {
    // One batch, so that each coefficient is one += of the kernel's sum (each batch adds its own).
    let (p, n) = (9, 13);
    let len = Layout::new(p).len();
    let k = Complex::new(2.0, 0.25);
    for (op, at) in [(Op::P2m, points(n, 2)), (Op::P2l, outside(n, 2))] {
        let d = moments(n, true, 3);
        let mut fresh = vec![0.0; 2 * len];
        raw(op, p, k, &at, &d, true, &mut fresh);
        // += onto a start: the start plus the kernel's own output.
        let start: Vec<f64> = (0..2 * len).map(|i| (i as f64).sin()).collect();
        let mut added = start.clone();
        raw(op, p, k, &at, &d, true, &mut added);
        for i in 0..2 * len {
            assert_eq!(
                added[i].to_bits(),
                (start[i] + fresh[i]).to_bits(),
                "{op:?}: += at {i}"
            );
        }
        // A used scratch of a larger degree gives the same bits.
        let level = Level::new(k, 1.0);
        let kernel = LeafDipoles::new(p + 7);
        let mut scratch = DipoleScratch::new(p + 7);
        let mut warm = vec![0.0; 2 * Layout::new(p + 7).len()];
        let other = moments(n, true, 11);
        let m = LeafMoments {
            values: &other,
            complex: true,
        };
        match op {
            Op::P2m => kernel.p2m(p + 7, &level, &at, m, &mut scratch, &mut warm),
            Op::P2l => kernel.p2l(p + 7, &level, &at, m, &mut scratch, &mut warm),
        }
        let mut again = vec![0.0; 2 * len];
        let m = LeafMoments {
            values: &d,
            complex: true,
        };
        match op {
            Op::P2m => kernel.p2m(p, &level, &at, m, &mut scratch, &mut again),
            Op::P2l => kernel.p2l(p, &level, &at, m, &mut scratch, &mut again),
        }
        assert_eq!(bits(&again), bits(&fresh), "{op:?}: the scratch");
    }
}

#[test]
#[should_panic(expected = "the moments must hold 6 values per point")]
fn short_moments_are_refused() {
    let level = Level::new(Complex::new(1.0, 0.0), 1.0);
    let mut out = vec![0.0; 2 * Layout::new(3).len()];
    LeafDipoles::new(3).p2m(
        3,
        &level,
        &[[0.1, 0.2, 0.3]],
        LeafMoments {
            values: &[1.0; 5],
            complex: true,
        },
        &mut DipoleScratch::new(3),
        &mut out,
    );
}
