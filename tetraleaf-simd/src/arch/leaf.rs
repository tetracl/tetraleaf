//! The bodies of [`LeafKernel`](crate::LeafKernel) (Helmholtz CH4.9c): Laplace's P2M of charges
//! and of dipoles and its L2P, written once over the vector layer and generated per ISA by
//! `arch::entries`, a leaf's points W at a time as the lanes of a vector.
//!
//! **Harmonics per lane.** [`regular`] and [`regular_grad`] restate
//! `tetraleaf_math::harmonics::{regular, regular_grad}` operation for operation (the diagonal by
//! ρ = x + iy scaled by 1/(2m), the three-term recurrence with c₁ = (2n − 1) z / d and
//! c₂ = −r² / d, the gradient ladder of CONVENTIONS §3.4), every operation an IEEE-rounded
//! multiplication, addition, subtraction or division of the layer, a negation exact. So each
//! lane's values are the scalar functions' bits on every ISA. The scaled point is
//! (x − c)/r per coordinate, as `tetraleaf_ref::Frame::scaled` forms it.
//!
//! **L2P** ([`l2p_body`]) contracts each lane's harmonics with the locals as
//! `tetraleaf_ref::leaf::l2p_many` does (per degree the order sum, then the doubling rule, then
//! the division by r or r²), so every target's potential and gradient are the reference's bits on
//! every ISA.
//!
//! **P2M** ([`p2m_body`], [`p2m_dipoles_body`]) adds each point's term q conj(Rₙᵐ) (or
//! d̂ · ∇ conj(Rₙᵐ)) not into the multipole directly but into one of [`PARTIALS`] partial sums
//! per coefficient and vector, point j into partial j mod [`PARTIALS`], in point order; at the
//! end of the leaf the partials are summed by a fixed pairwise tree and the total added to the
//! multipole. The partials do not depend on W (every lane of a vector is a partial of its own),
//! so the multipole is the same bits on every ISA, and depends on the points and charges in
//! their order alone; it differs from the reference's point-by-point sum by the order of the
//! additions (the kernel's contract, `LeafKernel`'s docs). A group of points short of
//! [`PARTIALS`] is padded with the frame's centre and zero charges or moments, whose terms are
//! zeros.
//!
//! **No closure over the layer.** The three components (a point's coordinates, the gradient's
//! contractions) are three-element arrays of direct calls, never a closure that calls the layer,
//! whether through `core::array::from_fn` and `map` or called directly: the bodies are
//! `#[inline(always)]` functions without target features, so a closure defined in one inherits
//! none, and where LLVM does not inline it (`core`'s generic, or a closure called three times)
//! it is a function compiled without the entry point's features, where every intrinsic is an
//! out-of-line call. On x86_64 the gradient's contractions, 3/4 of L2P's sums, ran so on AVX2
//! and AVX-512 (Helmholtz CH4.9d); NEON, aarch64's baseline, inlines anywhere.
//! `tools/entry_points.py calls` lists such calls.

use super::Simd;
use crate::SimdScalar;

/// The partial sums per coefficient of P2M (module documentation): the widest vector's lanes
/// (AVX-512 in f32), so that a group of points is a whole number of vectors on every ISA.
pub(crate) const PARTIALS: usize = 16;

/// idx(n, m) of CONVENTIONS §3.6: n² + n + m.
#[inline(always)]
fn idx(n: usize, m: isize) -> usize {
    (n * n + n).wrapping_add_signed(m)
}

/// The lanes' value of coefficient `i` in a lane-major buffer (`PARTIALS` values per
/// coefficient).
#[inline(always)]
fn get<T: SimdScalar, S: Simd<T>>(s: S, buffer: &[T], i: usize) -> S::V {
    s.load(&buffer[i * PARTIALS..])
}

/// Stores the lanes' value of coefficient `i`.
#[inline(always)]
fn put<T: SimdScalar, S: Simd<T>>(s: S, buffer: &mut [T], i: usize, v: S::V) {
    s.store(v, &mut buffer[i * PARTIALS..]);
}

/// Stores the complex value `(re, im)` of order m ≥ 0 at degree n (only `re` for m = 0).
#[inline(always)]
fn store<T: SimdScalar, S: Simd<T>>(
    s: S,
    out: &mut [T],
    n: usize,
    m: usize,
    (re, im): (S::V, S::V),
) {
    put(s, out, idx(n, m as isize), re);
    if m > 0 {
        put(s, out, idx(n, -(m as isize)), im);
    }
}

/// Loads the complex value of order m ≥ 0 at degree n (imaginary part `zero` for m = 0).
#[inline(always)]
fn load<T: SimdScalar, S: Simd<T>>(
    s: S,
    values: &[T],
    n: usize,
    m: usize,
    zero: S::V,
) -> (S::V, S::V) {
    let re = get(s, values, idx(n, m as isize));
    if m == 0 {
        (re, zero)
    } else {
        (re, get(s, values, idx(n, -(m as isize))))
    }
}

/// −v, exactly (a multiplication by −1).
#[inline(always)]
fn neg<T: SimdScalar, S: Simd<T>>(s: S, v: S::V) -> S::V {
    s.mul(v, s.splat(-T::one()))
}

/// The regular solid harmonics Rₙᵐ, n ≤ p, of the lanes' points (x, y, z) into `out`
/// (lane-major, real storage): `tetraleaf_math::harmonics::regular` per lane.
#[inline(always)]
pub(crate) fn regular<T: SimdScalar, S: Simd<T>>(
    s: S,
    p: usize,
    [x, y, z]: [S::V; 3],
    out: &mut [T],
) {
    let zero = s.splat(T::zero());
    let r2 = s.add(s.add(s.mul(x, x), s.mul(y, y)), s.mul(z, z));
    let minus_r2 = neg(s, r2);
    let mut diagonal = (s.splat(T::one()), zero);
    for m in 0..=p {
        if m > 0 {
            let scale = s.splat(T::one() / T::from_f64((2 * m) as f64));
            let (re, im) = diagonal;
            diagonal = (
                s.mul(s.sub(s.mul(x, re), s.mul(y, im)), scale),
                s.mul(s.add(s.mul(x, im), s.mul(y, re)), scale),
            );
        }
        store(s, out, m, m, diagonal);
        if m == p {
            break;
        }
        store(
            s,
            out,
            m + 1,
            m,
            (s.mul(z, diagonal.0), s.mul(z, diagonal.1)),
        );
        for n in m + 2..=p {
            let denominator = s.splat(T::from_f64(((n + m) * (n - m)) as f64));
            let c1 = s.div(
                s.mul(s.splat(T::from_f64((2 * n - 1) as f64)), z),
                denominator,
            );
            let c2 = s.div(minus_r2, denominator);
            let (r1, i1) = load(s, out, n - 1, m, zero);
            let (r2, i2) = load(s, out, n - 2, m, zero);
            let value = (
                s.add(s.mul(c1, r1), s.mul(c2, r2)),
                s.add(s.mul(c1, i1), s.mul(c2, i2)),
            );
            store(s, out, n, m, value);
        }
    }
}

/// The complex value of Xₙᵐ for any integer m from `values` (zero for |m| > n; the conjugate
/// symmetry of CONVENTIONS §3.3 for m < 0): `harmonics`' `value_at` per lane.
#[inline(always)]
fn value_at<T: SimdScalar, S: Simd<T>>(
    s: S,
    values: &[T],
    n: usize,
    m: isize,
    zero: S::V,
) -> (S::V, S::V) {
    let k = m.unsigned_abs();
    if k > n {
        return (zero, zero);
    }
    let (re, im) = load(s, values, n, k, zero);
    match (m < 0, k.is_multiple_of(2)) {
        (false, _) => (re, im),
        (true, true) => (re, neg(s, im)),
        (true, false) => (neg(s, re), im),
    }
}

/// The gradient ladder's store of degree n, order m: ∂x = (A − B)/2, ∂y = i (A + B)/2,
/// ∂z = C: `harmonics`' `store_ladder` with σ = 1 per lane.
#[inline(always)]
fn store_ladder<T: SimdScalar, S: Simd<T>>(
    s: S,
    [gx, gy, gz]: &mut [&mut [T]; 3],
    (n, m): (usize, usize),
    [(ar, ai), (br, bi), (cr, ci)]: [(S::V, S::V); 3],
) {
    let (half, one) = (s.splat(T::from_f64(0.5)), s.splat(T::one()));
    store(
        s,
        gx,
        n,
        m,
        (s.mul(s.sub(ar, br), half), s.mul(s.sub(ai, bi), half)),
    );
    store(
        s,
        gy,
        n,
        m,
        (
            s.mul(neg(s, s.add(ai, bi)), half),
            s.mul(s.add(ar, br), half),
        ),
    );
    store(s, gz, n, m, (s.mul(one, cr), s.mul(one, ci)));
}

/// The regular harmonics and their gradient: `harmonics::regular_grad` per lane.
#[inline(always)]
pub(crate) fn regular_grad<T: SimdScalar, S: Simd<T>>(
    s: S,
    p: usize,
    point: [S::V; 3],
    value: &mut [T],
    grad: &mut [&mut [T]; 3],
) {
    let zero = s.splat(T::zero());
    regular(s, p, point, value);
    store_ladder(s, grad, (0, 0), [(zero, zero); 3]);
    for n in 1..=p {
        for m in 0..=n {
            let k = m as isize;
            let a = value_at(s, value, n - 1, k - 1, zero);
            let b = value_at(s, value, n - 1, k + 1, zero);
            let c = value_at(s, value, n - 1, k, zero);
            store_ladder(s, grad, (n, m), [a, b, c]);
        }
    }
}

/// The lanes' scaled points (x − c)/r of `points` (W of them).
#[inline(always)]
fn scaled<T: SimdScalar, S: Simd<T>>(
    s: S,
    points: &[[T; 3]],
    centre: [T; 3],
    radius: T,
) -> [S::V; 3] {
    let xyz = s.load3(points);
    let r = s.splat(radius);
    [
        s.div(s.sub(xyz[0], s.splat(centre[0])), r),
        s.div(s.sub(xyz[1], s.splat(centre[1])), r),
        s.div(s.sub(xyz[2], s.splat(centre[2])), r),
    ]
}

/// Σₙ Σₘ Cₙᵐ Xₙᵐ per lane by the doubling rule: `tetraleaf_ref::leaf`'s `contract`.
#[inline(always)]
fn contract<T: SimdScalar, S: Simd<T>>(s: S, p: usize, coefficients: &[T], values: &[T]) -> S::V {
    let (two, mut sum) = (s.splat(T::from_f64(2.0)), s.splat(T::zero()));
    for n in 0..=p {
        let zero = idx(n, 0);
        let mut orders = s.splat(T::zero());
        for m in 1..=n as isize {
            let (re, im) = (idx(n, m), idx(n, -m));
            orders = s.sub(
                s.add(orders, s.mul(s.splat(coefficients[re]), get(s, values, re))),
                s.mul(s.splat(coefficients[im]), get(s, values, im)),
            );
        }
        sum = s.add(
            s.add(
                sum,
                s.mul(s.splat(coefficients[zero]), get(s, values, zero)),
            ),
            s.mul(two, orders),
        );
    }
    sum
}

/// The lane-major buffers of a call: the harmonics, their gradient, the P2M partials (`pub` in a
/// private module, so that the sealed trait can name it, as `AvailableIsa`).
pub struct Buffers<'a, T> {
    /// (p + 1)² × [`PARTIALS`] values.
    pub(crate) values: &'a mut [T],
    /// Three of (p + 1)² × [`PARTIALS`].
    pub(crate) grad: [&'a mut [T]; 3],
    /// m (p + 1)² × [`PARTIALS`] values (P2M).
    pub(crate) partials: &'a mut [T],
}

/// L2P of the m = `locals.len()` / (p + 1)² expansions at `targets` (module documentation): the
/// potentials `potential[v n + i]` and, with `GRADIENT`, the gradients `gradient[v n + i]`, added
/// to. The caller has checked the shapes.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `LeafKernel::l2p`, plus the layer"
)]
#[inline(always)]
pub(crate) fn l2p_body<T: SimdScalar, S: Simd<T>, const GRADIENT: bool>(
    s: S,
    p: usize,
    centre: [T; 3],
    radius: T,
    locals: &[T],
    targets: &[[T; 3]],
    buffers: Buffers<'_, T>,
    potential: &mut [T],
    gradient: &mut [[T; 3]],
) {
    let (w, n, len) = (S::W, targets.len(), (p + 1) * (p + 1));
    let Buffers {
        values, mut grad, ..
    } = buffers;
    let (r, r2) = (s.splat(radius), s.splat(radius * radius));
    let mut i = 0;
    while i < n {
        // A whole vector of targets, or the tail padded with the centre into a stack copy.
        let whole = i + w <= n;
        let mut padded = [centre; PARTIALS];
        let points: &[[T; 3]] = if whole {
            &targets[i..i + w]
        } else {
            padded[..n - i].copy_from_slice(&targets[i..]);
            &padded[..w]
        };
        let point = scaled(s, points, centre, radius);
        if GRADIENT {
            regular_grad(s, p, point, values, &mut grad);
        } else {
            regular(s, p, point, values);
        }
        for (c, expansion) in locals.chunks_exact(len).enumerate() {
            let at = c * n + i;
            let phi = s.div(contract(s, p, expansion, values), r);
            if whole {
                let sum = s.add(s.load(&potential[at..]), phi);
                s.store(sum, &mut potential[at..]);
            } else {
                let mut lanes = [T::zero(); PARTIALS];
                lanes[..n - i].copy_from_slice(&potential[at..at + n - i]);
                s.store(s.add(s.load(&lanes), phi), &mut lanes);
                potential[at..at + n - i].copy_from_slice(&lanes[..n - i]);
            }
            if GRADIENT {
                let g = [
                    s.div(contract(s, p, expansion, grad[0]), r2),
                    s.div(contract(s, p, expansion, grad[1]), r2),
                    s.div(contract(s, p, expansion, grad[2]), r2),
                ];
                if whole {
                    let old = s.load3(&gradient[at..at + w]);
                    let new = [
                        s.add(old[0], g[0]),
                        s.add(old[1], g[1]),
                        s.add(old[2], g[2]),
                    ];
                    s.store3(new, &mut gradient[at..at + w]);
                } else {
                    let mut lanes = [[T::zero(); 3]; PARTIALS];
                    lanes[..n - i].copy_from_slice(&gradient[at..at + n - i]);
                    let old = s.load3(&lanes[..w]);
                    let new = [
                        s.add(old[0], g[0]),
                        s.add(old[1], g[1]),
                        s.add(old[2], g[2]),
                    ];
                    s.store3(new, &mut lanes[..w]);
                    gradient[at..at + n - i].copy_from_slice(&lanes[..n - i]);
                }
            }
        }
        i += w;
    }
}

/// Adds the fixed pairwise tree of each coefficient's [`PARTIALS`] partials to `out` (module
/// documentation): ((p₀ + p₁) + (p₂ + p₃)) + …, then out + total.
#[inline(always)]
fn add_partials<T: SimdScalar>(partials: &[T], out: &mut [T]) {
    for (o, lanes) in out.iter_mut().zip(partials.as_chunks::<PARTIALS>().0) {
        let mut level = *lanes;
        let mut width = PARTIALS;
        while width > 1 {
            width /= 2;
            for k in 0..width {
                level[k] = level[2 * k] + level[2 * k + 1];
            }
        }
        *o = *o + level[0];
    }
}

/// P2M of the m = `multipoles.len()` / (p + 1)² charge vectors of `sources` (`charges[j m + v]`)
/// into `multipoles` (module documentation). The caller has checked the shapes.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `LeafKernel::p2m`, plus the layer"
)]
#[inline(always)]
pub(crate) fn p2m_body<T: SimdScalar, S: Simd<T>>(
    s: S,
    p: usize,
    centre: [T; 3],
    radius: T,
    sources: &[[T; 3]],
    charges: &[T],
    buffers: Buffers<'_, T>,
    multipoles: &mut [T],
) {
    let (w, len) = (S::W, (p + 1) * (p + 1));
    let m = multipoles.len() / len;
    let Buffers {
        values, partials, ..
    } = buffers;
    let partials = &mut partials[..m * len * PARTIALS];
    partials.fill(T::zero());
    for (group, group_charges) in sources.chunks(PARTIALS).zip(charges.chunks(PARTIALS * m)) {
        let mut points = [centre; PARTIALS];
        points[..group.len()].copy_from_slice(group);
        let mut q = [T::zero(); PARTIALS];
        for o in (0..PARTIALS).step_by(w) {
            let point = scaled(s, &points[o..o + w], centre, radius);
            regular(s, p, point, values);
            for v in 0..m {
                for (lane, q) in q[..w].iter_mut().enumerate() {
                    *q = group_charges
                        .get((o + lane) * m + v)
                        .copied()
                        .unwrap_or(T::zero());
                }
                let qv = s.load(&q[..w]);
                let acc = &mut partials[v * len * PARTIALS..(v + 1) * len * PARTIALS];
                for n in 0..=p {
                    for k in -(n as isize)..=n as isize {
                        let i = idx(n, k);
                        let at = i * PARTIALS + o;
                        let term = s.mul(qv, get(s, values, i));
                        let old = s.load(&acc[at..]);
                        let new = if k < 0 {
                            s.sub(old, term)
                        } else {
                            s.add(old, term)
                        };
                        s.store(new, &mut acc[at..]);
                    }
                }
            }
        }
    }
    for (partials, multipole) in partials
        .chunks_exact(len * PARTIALS)
        .zip(multipoles.chunks_exact_mut(len))
    {
        add_partials(partials, multipole);
    }
}

/// P2M of the dipoles `dipoles` at `sources` into `multipole` (one vector; module
/// documentation): each term d̂ · ∇ conj(Rₙᵐ) with d̂ = d/r, as `tetraleaf_ref::leaf::p2m_dipoles`
/// forms it. The caller has checked the shapes.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `LeafKernel::p2m_dipoles`, plus the layer"
)]
#[inline(always)]
pub(crate) fn p2m_dipoles_body<T: SimdScalar, S: Simd<T>>(
    s: S,
    p: usize,
    centre: [T; 3],
    radius: T,
    sources: &[[T; 3]],
    dipoles: &[[T; 3]],
    buffers: Buffers<'_, T>,
    multipole: &mut [T],
) {
    let (w, len) = (S::W, (p + 1) * (p + 1));
    let Buffers {
        values,
        mut grad,
        partials,
    } = buffers;
    let partials = &mut partials[..len * PARTIALS];
    partials.fill(T::zero());
    let r = s.splat(radius);
    for (group, group_dipoles) in sources.chunks(PARTIALS).zip(dipoles.chunks(PARTIALS)) {
        let mut points = [centre; PARTIALS];
        points[..group.len()].copy_from_slice(group);
        let mut moments = [[T::zero(); 3]; PARTIALS];
        moments[..group.len()].copy_from_slice(group_dipoles);
        for o in (0..PARTIALS).step_by(w) {
            let point = scaled(s, &points[o..o + w], centre, radius);
            regular_grad(s, p, point, values, &mut grad);
            let d = s.load3(&moments[o..o + w]);
            let d = [s.div(d[0], r), s.div(d[1], r), s.div(d[2], r)];
            for n in 0..=p {
                for k in -(n as isize)..=n as isize {
                    let i = idx(n, k);
                    let at = i * PARTIALS + o;
                    let term = s.add(
                        s.add(
                            s.mul(d[0], get(s, grad[0], i)),
                            s.mul(d[1], get(s, grad[1], i)),
                        ),
                        s.mul(d[2], get(s, grad[2], i)),
                    );
                    let old = s.load(&partials[at..]);
                    let new = if k < 0 {
                        s.sub(old, term)
                    } else {
                        s.add(old, term)
                    };
                    s.store(new, &mut partials[at..]);
                }
            }
        }
    }
    add_partials(partials, multipole);
}
