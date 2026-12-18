//! Laplace's leaf operators bound to one ISA (Helmholtz CH4.9c): P2M of charges and of dipoles and
//! L2P, vectorised over a leaf's points (`arch::leaf`).

use std::marker::PhantomData;

use crate::arch::AvailableIsa;
use crate::arch::leaf::{Buffers, PARTIALS};
use crate::{Isa, IsaUnavailable, SimdScalar};

/// Laplace's P2M and L2P on one available [`Isa`] (Helmholtz CH4.9c), a leaf's points as the lanes
/// of vectors: the kernels of `tetraleaf_ref::leaf::{p2m_many, p2m_dipoles, l2p_many}` at a frame
/// (centre c, radius r), in the same layouts (CONVENTIONS §3.6, §3.7, §3.13 "Several charge
/// vectors").
///
/// - **Harmonics and L2P.** Each point's regular solid harmonics (and gradient) and L2P's
///   contraction are the reference's operations in its order, lane by lane, so L2P's potentials
///   and gradients are `tetraleaf_ref::leaf::l2p_many`'s bits, on every ISA.
/// - **P2M.** Each point's terms go into one of 16 partial sums per coefficient and vector (point
///   j into partial j mod 16), summed at the end of the call by a fixed pairwise tree and added to
///   the multipole: the same bits on every ISA, a function of the points in their order; against
///   the reference's point-by-point sum it differs by the order of additions only, so every
///   coefficient is within (n_points + 4) u_T of the sum of its terms' absolute values (the
///   contract, tested with the bound C · n · u_T Σ|terms|, C = 2). Vector v of several is the
///   one-vector call's bits.
///
/// The kernel is stateless; its buffers are a [`LeafScratch`] per thread. It neither allocates nor
/// spawns threads.
///
/// ```
/// use tetraleaf_simd::{Isa, LeafKernel, LeafScratch};
///
/// let p = 4;
/// let kernel = LeafKernel::<f64>::new(Isa::detect()).unwrap();
/// let mut scratch = LeafScratch::new(p, 1);
/// let len = (p + 1) * (p + 1);
/// let mut multipole = vec![0.0; len];
/// let sources = [[0.1, 0.2, -0.3], [-0.2, 0.1, 0.4]];
/// kernel.p2m(p, [0.0; 3], 1.0, &sources, &[1.0, -0.5], &mut scratch, &mut multipole);
/// assert_eq!(multipole[0], 0.5); // R₀⁰ = 1: the total charge
/// let mut potential = [0.0];
/// kernel.l2p(p, [0.0; 3], 1.0, &multipole, &[[0.0; 3]], &mut scratch, &mut potential, None);
/// assert_eq!(potential[0], 0.5); // at the centre only L₀⁰ counts
/// ```
#[derive(Clone, Copy, Debug)]
pub struct LeafKernel<T: SimdScalar> {
    /// The ISA, checked to be available by every constructor.
    isa: AvailableIsa,
    /// The precision.
    precision: PhantomData<T>,
}

/// The buffers of [`LeafKernel`]'s calls up to a degree and a number of vectors (Helmholtz CH4.9c):
/// a point's harmonics and their gradient as lanes, and P2M's partial sums. One per thread;
/// allocated once, by [`new`](Self::new).
#[derive(Clone, Debug)]
pub struct LeafScratch<T> {
    p: usize,
    vectors: usize,
    values: Vec<T>,
    grad: [Vec<T>; 3],
    partials: Vec<T>,
}

impl<T: SimdScalar> LeafScratch<T> {
    /// Buffers for degrees up to `p` and up to `vectors` charge vectors (at least one).
    pub fn new(p: usize, vectors: usize) -> Self {
        let len = (p + 1) * (p + 1) * PARTIALS;
        let vectors = vectors.max(1);
        Self {
            p,
            vectors,
            values: vec![T::zero(); len],
            grad: core::array::from_fn(|_| vec![T::zero(); len]),
            partials: vec![T::zero(); vectors * len],
        }
    }

    /// The largest degree the buffers hold.
    pub fn degree(&self) -> usize {
        self.p
    }

    /// The most charge vectors the buffers hold.
    pub fn vectors(&self) -> usize {
        self.vectors
    }

    /// The bytes the buffers hold.
    pub fn bytes(&self) -> usize {
        (4 * self.values.len() + self.partials.len()) * size_of::<T>()
    }

    /// The buffers for degree p, after checking that they hold it and `vectors` vectors.
    fn buffers(&mut self, p: usize, vectors: usize) -> Buffers<'_, T> {
        assert!(
            p <= self.p,
            "the scratch holds degrees up to {}, not {p}",
            self.p
        );
        assert!(
            vectors <= self.vectors,
            "the scratch holds up to {} vectors, not {vectors}",
            self.vectors
        );
        let len = (p + 1) * (p + 1) * PARTIALS;
        let [gx, gy, gz] = &mut self.grad;
        Buffers {
            values: &mut self.values[..len],
            grad: [&mut gx[..len], &mut gy[..len], &mut gz[..len]],
            partials: &mut self.partials[..vectors * len],
        }
    }
}

impl<T: SimdScalar> LeafKernel<T> {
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

    /// P2M of point charges at the frame (`centre`, `radius`): adds Σⱼ qⱼ conj(Rₙᵐ(uⱼ)),
    /// uⱼ = (yⱼ − c)/r, to each of the m = `multipoles.len()` / (p + 1)² multipoles, the m charges
    /// of source j at `charges[j m ..]` (`tetraleaf_ref::leaf::p2m_many`; the type's docs for the
    /// order of the sums).
    ///
    /// # Panics
    ///
    /// If `multipoles.len()` is not a multiple of (p + 1)², `charges.len()` is not m times
    /// `sources.len()`, or the scratch does not hold degree p and m vectors.
    #[expect(
        clippy::too_many_arguments,
        reason = "a frame, the points and their charges, the scratch"
    )]
    pub fn p2m(
        &self,
        p: usize,
        centre: [T; 3],
        radius: T,
        sources: &[[T; 3]],
        charges: &[T],
        scratch: &mut LeafScratch<T>,
        multipoles: &mut [T],
    ) {
        let len = (p + 1) * (p + 1);
        assert!(
            multipoles.len().is_multiple_of(len),
            "`multipoles` must hold a multiple of (p + 1)² = {len} values, got {}",
            multipoles.len()
        );
        let m = multipoles.len() / len;
        assert_eq!(
            charges.len(),
            m * sources.len(),
            "`charges` must hold {m} values per source"
        );
        if m == 0 || sources.is_empty() {
            return;
        }
        let buffers = scratch.buffers(p, m);
        T::leaf_p2m(
            self.isa, p, centre, radius, sources, charges, buffers, multipoles,
        );
    }

    /// P2M of point dipoles at the frame (`centre`, `radius`): adds Σⱼ d̂ⱼ · ∇ conj(Rₙᵐ)(uⱼ),
    /// d̂ⱼ = dⱼ/r, to `multipole` (`tetraleaf_ref::leaf::p2m_dipoles`; the type's docs for the
    /// order of the sums).
    ///
    /// # Panics
    ///
    /// If `multipole.len()` is not (p + 1)², `dipoles.len()` is not `sources.len()`, or the
    /// scratch does not hold degree p.
    #[expect(
        clippy::too_many_arguments,
        reason = "a frame, the points and their moments, the scratch"
    )]
    pub fn p2m_dipoles(
        &self,
        p: usize,
        centre: [T; 3],
        radius: T,
        sources: &[[T; 3]],
        dipoles: &[[T; 3]],
        scratch: &mut LeafScratch<T>,
        multipole: &mut [T],
    ) {
        let len = (p + 1) * (p + 1);
        assert_eq!(
            multipole.len(),
            len,
            "`multipole` must hold (p + 1)² = {len} values"
        );
        assert_eq!(
            dipoles.len(),
            sources.len(),
            "`dipoles` must hold one moment per source"
        );
        if sources.is_empty() {
            return;
        }
        let buffers = scratch.buffers(p, 1);
        T::leaf_p2m_dipoles(
            self.isa, p, centre, radius, sources, dipoles, buffers, multipole,
        );
    }

    /// L2P of the m = `locals.len()` / (p + 1)² local expansions at the frame (`centre`,
    /// `radius`): adds (1/r) Σ L̃ₙᵐ Rₙᵐ(v) to `potential[v n + i]` and, with `gradient`,
    /// (1/r²) Σ L̃ₙᵐ ∇Rₙᵐ(v) to `gradient[v n + i]`, v = (xᵢ − c)/r, for the n targets: the bits of
    /// `tetraleaf_ref::leaf::l2p_many`.
    ///
    /// # Panics
    ///
    /// If `locals.len()` is not a multiple of (p + 1)², `potential` (or a given `gradient`) does not
    /// hold m values per target, or the scratch does not hold degree p.
    #[expect(
        clippy::too_many_arguments,
        reason = "a frame, the locals, the targets, the scratch, the outputs"
    )]
    pub fn l2p(
        &self,
        p: usize,
        centre: [T; 3],
        radius: T,
        locals: &[T],
        targets: &[[T; 3]],
        scratch: &mut LeafScratch<T>,
        potential: &mut [T],
        gradient: Option<&mut [[T; 3]]>,
    ) {
        let len = (p + 1) * (p + 1);
        assert!(
            locals.len().is_multiple_of(len),
            "`locals` must hold a multiple of (p + 1)² = {len} values, got {}",
            locals.len()
        );
        let m = locals.len() / len;
        assert_eq!(
            potential.len(),
            m * targets.len(),
            "`potential` must hold {m} values per target"
        );
        if let Some(g) = gradient.as_deref() {
            assert_eq!(
                g.len(),
                m * targets.len(),
                "`gradient` must hold {m} values per target"
            );
        }
        if m == 0 || targets.is_empty() {
            return;
        }
        let buffers = scratch.buffers(p, 1);
        T::leaf_l2p(
            self.isa, p, centre, radius, locals, targets, buffers, potential, gradient,
        );
    }
}
