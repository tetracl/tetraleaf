//! The bodies of [`DiagonalKernel`](crate::DiagonalKernel) (Helmholtz CH4.2d): the diagonal
//! form's column product and its pair, written once over the vector layer and generated per ISA
//! by `arch::entries`.
//!
//! **The product** ([`product_body`]): C[m × n] += A[m × k] X[k × n], row-major with leading
//! dimensions, each element the chain c ← c + a·x over l = 0, 1, …, k − 1 in turn, the product
//! and the sum rounded apart: `tetraleaf_tables`' `gemm_acc`. The columns of X and C are
//! contiguous, so a register tile holds `R` rows of C by `V` vectors of columns, A's element is
//! broadcast and X's row loaded; the columns left over run on the scalar layer, the rows left over
//! by tiles of one row. Every element's chain is its own, so every ISA equals the scalar layer
//! bit for bit, whatever the tile.
//!
//! **The pair** ([`pair_body`]): g[j] += w[j] · f[j] along a run of complex samples (interleaved,
//! re then im), or g[j] += w[L − 1 − j] · f[j] with w read backwards. The complex product is
//! num-complex's, re = wr fr − wi fi and im = wr fi + wi fr, each product and sum rounded apart,
//! then the sums g + (re, im): the vector form ([`ComplexSimd::complex_mul_add`]) forms the four
//! products by duplicated and swapped lanes and combines them by one subtraction and one addition
//! per complex value, the same IEEE operations, so every ISA equals the scalar loop bit for bit.

use tetraleaf_math::Complex;

use super::Simd;
use super::scalar::Scalar;
use crate::SimdScalar;

/// The complex operations of a vector ISA whose vectors hold W/2 interleaved complex values
/// (Helmholtz CH4.2d). Not implemented on the scalar layer, whose one lane holds no complex.
pub(crate) trait ComplexSimd<T: SimdScalar>: Simd<T> {
    /// g + w · f per complex lane: the products wr fr, wi fi, wr fi and wi fr rounded, then
    /// re = wr fr − wi fi and im = wr fi + wi fr rounded, then the sums with g rounded.
    fn complex_mul_add(self, g: Self::V, w: Self::V, f: Self::V) -> Self::V;

    /// The complex lanes in reverse order (each value's re and im kept together).
    fn reverse_complex(self, v: Self::V) -> Self::V;
}

/// C[m × n] += A[m × k] X[k × n] on the layer `s` with tiles of `R` rows by `V` vectors (module
/// documentation): row i of A at `a[i lda..][..k]`, row l of X at `x[l ldx..][..n]`, row i of C at
/// `c[i ldc..][..n]`. The caller has checked the shapes.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `DiagonalKernel::product`, plus the layer"
)]
#[inline(always)]
pub(crate) fn product_body<T: SimdScalar, S: Simd<T>, const R: usize, const V: usize>(
    s: S,
    m: usize,
    n: usize,
    k: usize,
    a: &[T],
    lda: usize,
    x: &[T],
    ldx: usize,
    c: &mut [T],
    ldc: usize,
) {
    if m == 0 || n == 0 || k == 0 {
        return;
    }
    let (w, tile) = (S::W, V * S::W);
    let mut i = 0;
    while i + R <= m {
        let mut j = 0;
        while j + tile <= n {
            product_tile::<T, S, R, V>(s, i, j, k, a, lda, x, ldx, c, ldc);
            j += tile;
        }
        while j + w <= n {
            product_tile::<T, S, R, 1>(s, i, j, k, a, lda, x, ldx, c, ldc);
            j += w;
        }
        while j < n {
            product_tile::<T, Scalar, R, 1>(Scalar, i, j, k, a, lda, x, ldx, c, ldc);
            j += 1;
        }
        i += R;
    }
    while i < m {
        let mut j = 0;
        while j + tile <= n {
            product_tile::<T, S, 1, V>(s, i, j, k, a, lda, x, ldx, c, ldc);
            j += tile;
        }
        while j + w <= n {
            product_tile::<T, S, 1, 1>(s, i, j, k, a, lda, x, ldx, c, ldc);
            j += w;
        }
        while j < n {
            product_tile::<T, Scalar, 1, 1>(Scalar, i, j, k, a, lda, x, ldx, c, ldc);
            j += 1;
        }
        i += 1;
    }
}

/// Rows i .. i + R by columns j .. j + V W of C: loaded once, every l in order, stored once.
#[expect(
    clippy::too_many_arguments,
    reason = "the product's arguments and the tile's corner"
)]
#[inline(always)]
fn product_tile<T: SimdScalar, S: Simd<T>, const R: usize, const V: usize>(
    s: S,
    i: usize,
    j: usize,
    k: usize,
    a: &[T],
    lda: usize,
    x: &[T],
    ldx: usize,
    c: &mut [T],
    ldc: usize,
) {
    let w = S::W;
    let rows: [&[T]; R] = core::array::from_fn(|r| &a[(i + r) * lda..][..k]);
    let mut acc: [[S::V; V]; R] =
        core::array::from_fn(|r| core::array::from_fn(|v| s.load(&c[(i + r) * ldc + j + v * w..])));
    for l in 0..k {
        let row = &x[l * ldx + j..][..V * w];
        let xv: [S::V; V] = core::array::from_fn(|v| s.load(&row[v * w..]));
        for (acc_r, a_r) in acc.iter_mut().zip(&rows) {
            let av = s.splat(a_r[l]);
            for (acc_rv, &x_v) in acc_r.iter_mut().zip(&xv) {
                *acc_rv = s.add(*acc_rv, s.mul(av, x_v));
            }
        }
    }
    for (r, acc_r) in acc.iter().enumerate() {
        for (v, &value) in acc_r.iter().enumerate() {
            s.store(value, &mut c[(i + r) * ldc + j + v * w..]);
        }
    }
}

/// g[j] += w[j] · f[j] (or w[L − 1 − j] · f[j] with `reverse`) for the L complex values of `g`,
/// as real slices of 2L values each, on the layer `s` (module documentation); the values left
/// over after whole vectors by [`pair_scalar`]'s operations. The caller has checked the lengths.
#[inline(always)]
pub(crate) fn pair_body<T: SimdScalar, S: ComplexSimd<T>>(
    s: S,
    g: &mut [T],
    f: &[T],
    w: &[T],
    reverse: bool,
) {
    let (len, lanes) = (g.len() / 2, S::W / 2);
    let mut j = 0;
    if reverse {
        while j + lanes <= len {
            let wv = s.reverse_complex(s.load(&w[2 * (len - j - lanes)..]));
            let value = s.complex_mul_add(s.load(&g[2 * j..]), wv, s.load(&f[2 * j..]));
            s.store(value, &mut g[2 * j..]);
            j += lanes;
        }
    } else {
        while j + lanes <= len {
            let value = s.complex_mul_add(
                s.load(&g[2 * j..]),
                s.load(&w[2 * j..]),
                s.load(&f[2 * j..]),
            );
            s.store(value, &mut g[2 * j..]);
            j += lanes;
        }
    }
    while j < len {
        let at = if reverse { len - 1 - j } else { j };
        let value = Complex::new(g[2 * j], g[2 * j + 1])
            + Complex::new(w[2 * at], w[2 * at + 1]) * Complex::new(f[2 * j], f[2 * j + 1]);
        g[2 * j] = value.re;
        g[2 * j + 1] = value.im;
        j += 1;
    }
}

/// [`pair_body`] on the scalar path: num-complex's `g + w · f` per value, the reference.
pub(crate) fn pair_scalar<T: SimdScalar>(g: &mut [T], f: &[T], w: &[T], reverse: bool) {
    let len = g.len() / 2;
    for j in 0..len {
        let at = if reverse { len - 1 - j } else { j };
        let value = Complex::new(g[2 * j], g[2 * j + 1])
            + Complex::new(w[2 * at], w[2 * at + 1]) * Complex::new(f[2 * j], f[2 * j + 1]);
        g[2 * j] = value.re;
        g[2 * j + 1] = value.im;
    }
}
