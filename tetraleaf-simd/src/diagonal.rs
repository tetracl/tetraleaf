//! The diagonal form's kernels bound to one ISA (Helmholtz CH4.2d; tetraleaf-tables'
//! `helmholtz::diagonal`): its conversions' column product and its pair step.

use std::marker::PhantomData;

use tetraleaf_math::Complex;

use crate::arch::AvailableIsa;
use crate::{Isa, IsaUnavailable, SimdScalar};

/// The diagonal form's kernels on one available [`Isa`] (Helmholtz CH4.2d): the column product of
/// its conversions ([`product`](Self::product)) and the pair step of its M2L
/// ([`pair`](Self::pair)).
///
/// Each gives every value the chain of its scalar form, the product and the sum rounded apart, so
/// the results are the same bits on every ISA (tested against the scalar loops; no fused
/// multiply–add, no reassociation). The kernel is stateless: it is `Copy`, `Send` and `Sync`.
///
/// ```
/// use tetraleaf_math::Complex;
/// use tetraleaf_simd::{DiagonalKernel, Isa};
///
/// let kernel = DiagonalKernel::<f64>::new(Isa::detect()).unwrap();
/// // C (1 × 2) += A (1 × 2) X (2 × 2), row-major.
/// let mut c = [1.0, 1.0];
/// kernel.product(1, 2, 2, &[1.0, 2.0], 2, &[1.0, 2.0, 3.0, 4.0], 2, &mut c, 2);
/// assert_eq!(c, [8.0, 11.0]);
/// // g += w · f, w read backwards.
/// let mut g = [Complex::new(0.0, 0.0); 2];
/// let f = [Complex::new(1.0, 0.0), Complex::new(0.0, 1.0)];
/// let w = [Complex::new(2.0, 0.0), Complex::new(0.0, 3.0)];
/// kernel.pair(&mut g, &f, &w, true);
/// assert_eq!(g, [Complex::new(0.0, 3.0), Complex::new(0.0, 2.0)]);
/// ```
#[derive(Clone, Copy, Debug)]
pub struct DiagonalKernel<T: SimdScalar> {
    /// The ISA, checked to be available by every constructor.
    isa: AvailableIsa,
    /// The precision.
    precision: PhantomData<T>,
}

impl<T: SimdScalar> DiagonalKernel<T> {
    /// The kernel on `isa`.
    ///
    /// # Errors
    ///
    /// [`IsaUnavailable`] if this machine cannot run `isa` ([`Isa::is_available`]).
    pub fn new(isa: Isa) -> Result<Self, IsaUnavailable> {
        Ok(Self {
            isa: AvailableIsa::new(isa)?,
            precision: PhantomData,
        })
    }

    /// The kernel on the default ISA of this machine, [`Isa::detect`].
    pub fn detect() -> Self {
        Self::new(Isa::detect()).expect("`Isa::detect` returns an available ISA")
    }

    /// The ISA the kernel runs on.
    pub fn isa(&self) -> Isa {
        self.isa.isa()
    }

    /// C[m × n] += A[m × k] X[k × n], row-major: row i of A is `a[i lda..][..k]`, row l of X
    /// `x[l ldx..][..n]`, row i of C `c[i ldc..][..n]`. Every element receives
    /// c ← c + A[i, l] · X[l, j] for l = 0, 1, …, k − 1 in turn, the product and the sum rounded
    /// apart, from its own row of A and column of X only: the chain of tetraleaf-tables'
    /// diagonal conversions (`gemm_acc`), bit for bit on every ISA. Nothing happens if m, n or k
    /// is 0. The kernel neither allocates nor spawns threads and writes only into `c`.
    ///
    /// # Panics
    ///
    /// If m, n and k are positive and a leading dimension is shorter than its row (`lda < k`,
    /// `ldx < n`, `ldc < n`) or a matrix's last row ends beyond its slice.
    #[expect(
        clippy::too_many_arguments,
        reason = "three row-major matrices with their shapes and leading dimensions"
    )]
    pub fn product(
        &self,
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
        let fits = |rows: usize, len: usize, ld: usize, values: usize, what: &str| {
            assert!(
                ld >= len,
                "the leading dimension of {what}, {ld}, is below its rows' {len}"
            );
            let end = (rows - 1) * ld + len;
            assert!(
                end <= values,
                "{what} ends at {end}, beyond its {values} values"
            );
        };
        fits(m, k, lda, a.len(), "`a`");
        fits(k, n, ldx, x.len(), "`x`");
        fits(m, n, ldc, c.len(), "`c`");
        T::diagonal_product(self.isa, m, n, k, a, lda, x, ldx, c, ldc);
    }

    /// The diagonal pair step along a run of samples: `g[j] += w[j] · f[j]` for every j, or with
    /// `reverse` `g[j] += w[L − 1 − j] · f[j]` (L = `g.len()`), each value num-complex's
    /// `g + w * f`: re = wr fr − wi fi and im = wr fi + wi fr, each product and sum rounded apart,
    /// then the sums; bit for bit on every ISA.
    ///
    /// # Panics
    ///
    /// If `f` or `w` is not as long as `g`.
    pub fn pair(&self, g: &mut [Complex<T>], f: &[Complex<T>], w: &[Complex<T>], reverse: bool) {
        assert_eq!(f.len(), g.len(), "`f` must hold as many values as `g`");
        assert_eq!(w.len(), g.len(), "`w` must hold as many values as `g`");
        T::diagonal_pair(self.isa, g, f, w, reverse);
    }
}
