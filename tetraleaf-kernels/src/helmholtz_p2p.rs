//! The device P2P of the Helmholtz family (Helmholtz CH7.2b1): the near field of one level
//! for complex k (the complex path, real or complex charges) and for Yukawa (k = iκ, the
//! real path), potential and optionally gradient, in f64, on the GPU layouts of [`P2pLayout`]
//! (CONVENTIONS §3.13, "Device kernels", and §3.15; docs/design/helmholtz-fmm-proposal.md
//! §5.7, §6.5; the host kernel's formulation, docs/design/simd-p2p.md §4.12).
//!
//! # What it computes
//!
//! One call covers one level's rows of the plan's near view, as Laplace's [`p2p`](crate::p2p)
//! does: row r is the target leaf `first_leaf + r`, its entries the source leaves of its near
//! list, the leaf itself included, added in **row order** and within a leaf in **point
//! order** (the order of `tetraleaf-exec`'s `HelmholtzOperator`). Each target x of the leaf
//! adds, into the target output, starting from the value already there,
//!
//! φ̂ += Σ q e^{ik̂r}/r and ĝ += Σ q (ik̂r − 1) e^{ik̂r} d / r³, d = u_t − ŷ, r = |d|,
//!
//! in the target leaf's units: u_t the target's leaf-scaled position, ŷ the source's
//! (`fma(r̂, u_s, ĉ)`, exact frames from [`LeafCoordinates`], as Laplace's kernels form them),
//! and k̂ the wavenumber in the target leaf's units, one per call (the level's), rounded once
//! to T at the launch. Every output is split into planes (real, then imaginary), and nothing
//! complex lives on the device (proposal §2, constraint 4).
//!
//! # The two paths ([`HelmholtzP2pKind`])
//!
//! - **Complex** (`HelmholtzOperator`'s `p2p_charges`): m charge vectors of c real columns each
//!   (c = 1 for real charges, 2 for complex: Re q, Im q), point-major in the source chunk
//!   (point j, vector v, part a at 3n + j c m + c v + a); vector v adds into the output columns
//!   2v (Re) and 2v + 1 (Im) of the target chunk.
//! - **Yukawa** (`p2p_yukawa`): w real charge columns (point j, column v at 3n + j w + v), column
//!   v into output column v, in real arithmetic: the kernel e^{−κ̂r}/r with κ̂ = Im k̂.
//!
//! The target chunk of a leaf of n points holds the o output columns' potentials, then their
//! gradients (CONVENTIONS §3.13, "Several charge vectors"): column v's φ̂ at v n + i, its ĝ at
//! o n + 3 (v n + i), with o = 2m (complex) or w (Yukawa). The cubes along z are the vectors
//! (or Yukawa's columns), each the one-vector kernel on its own, so vector v of a launch is the
//! one-vector launch on vector v bit for bit.
//!
//! # Formulation
//!
//! simd-p2p.md §4.12's arithmetic, term for term, under the device rules of §3.13 (ŷ by an
//! explicit `fma`; ρ masked by compare and select, never multiplied by a mask; every result
//! that must be pinned an explicit `fma`), with a = Re q, b = Im q:
//!
//! ```text
//! r² = fma(d₂, d₂, fma(d₁, d₁, d₀ d₀));  ρ = select(r² == 0, 0, inverse_sqrt(r²));  r = r² ρ
//! θ = Re(k̂) r;  s = sin θ;  c = cos θ
//! damped (Im k̂ > 0):  E = exp((−Im k̂) r);  u_a = a E,  u_b = b E      undamped: u = q
//! real q:     p_r = u_a c;  p_i = u_a s
//! complex q:  p_r = fma(−u_b, s, u_a c);  p_i = fma(u_b, c, u_a s)
//! potential only:  φ_r = fma(p_r, ρ, φ_r);  φ_i = fma(p_i, ρ, φ_i)
//! with gradients:  t = p ρ (both parts);  φ += t;  f = fma(Im k̂, r, 1) (damped; else 1)
//!                  h_r = fma(t_i, θ, t_r f);  h_i = fma(−t_r, θ, t_i f)
//!                  ρ₂ = ρ ρ;  ĝₖ,r = fma(−(h_r ρ₂), dₖ, ĝₖ,r);  ĝₖ,i = fma(−(h_i ρ₂), dₖ, ĝₖ,i)
//! Yukawa:  E = exp((−κ̂) r);  p = q E;  φ = fma(p, ρ, φ), or t = p ρ, φ += t,
//!          h = t fma(κ̂, r, 1), ĝₖ = fma(−(h ρ₂), dₖ, ĝₖ)
//! ```
//!
//! A lane with r² = 0 has ρ = r = θ = 0, s = 0, c = 1 and E = 1 and adds zeros: a pair whose
//! points coincide adds nothing. The sine, cosine and exponential are CubeCL's (`sin`, `cos`,
//! `exp`), adopted by CH7.2b1's rule (the pair terms within the contract below on the CPU
//! runtime and CUDA over the whole domain; the record `docs/helmholtz/tasks/CH7.2b1.md`).
//!
//! Each target's accumulators are loaded from the output, updated term by term in the order
//! above and stored once per target block: splitting a row into calls at any leaf boundary
//! gives the same bits, and so do repeated launches. No atomics: every output value has one
//! owning unit per launch.
//!
//! # Contract
//!
//! The host kernel's (simd-p2p.md §4.12), per term and part against
//! `tetraleaf_ref::helmholtz::p2p` in f64: the potential within (32 + 12 |k̂| r) u_T relative
//! to |q| e^{−Im(k̂) r}/r; each part of each gradient component within (66 + 12 |k̂| r) u_T
//! relative to |q| (1 + |k̂| r) e^{−Im(k̂) r}/r², on the kernel domain of §3.13 for
//! Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512 (the terms beyond Re(k̂) r = 2¹⁰ unspecified).
//!
//! # Layouts and precision
//!
//! The GPU layouts [`P2pLayout::Cube`] and [`P2pLayout::Plane`] (Laplace's tiles: one group
//! per target leaf, a shared-memory tile of mapped sources and their c charges); the CPU runtime
//! runs them for correctness. The Helmholtz kernels have no CPU layout of their own (the
//! roadmap's CH7.5f note): [`P2pLayout::Cpu`] is refused. f64 only at H7's close (the plan to
//! H9.G, decision 7): f32 is refused; its contract is the roadmap's CH7.7.
//!
//! # Dipoles (Helmholtz CH7.2b2)
//!
//! With dipole sources ([`HelmholtzP2pInputs::source_kind`]; CONVENTIONS §3.15, "Dipole sources")
//! a source of moment d̂ (in its leaf's units) adds the terms of
//! `tetraleaf_ref::helmholtz::p2p::p2p_dipoles` at w = u_t − ŷ with the moment in the target's
//! units, d = r̂(s|t) d̂ (exact, a power of two; d̂ itself for s = t), as `tetraleaf-exec`'s
//! `HelmholtzOperator` passes them to the reference:
//!
//! φ̂ += (d · w)(1 − ik̂r) e^{ik̂r}/r³ and ĝ += e^{ik̂r}/r³ ((1 − ik̂r) d + (d · w)(k̂²r² − 3 + 3ik̂r) w/r²),
//!
//! the moment never conjugated, on Yukawa's path the real form at k̂ = iκ̂ per charge column. The
//! source chunk is `tetraleaf-exec`'s (CONVENTIONS §3.15, "Storage"): per leaf of n points the n
//! triples, then with charges the n points' w charge columns, then the n points' moments, 3w
//! values each (point j, component a, column or part v at 3n + q w n + 3w j + w a + v, q = 1 with
//! charges); on the complex path w = c (1: real moments, 2: complex, Re then Im) and a launch
//! with dipoles has one vector; on Yukawa's path column v's moments are its own real triples.
//! Each entry of a row adds the leaf's charges first (the charge formulation above, operation
//! for operation) and then its moments, as the host's P2P does per pair of leaves; one launch, a
//! kernel of its own (`helmholtz_dipole_tiled_kernel`) with the charge kernel's groups, tiles and
//! order, its tile 3 + 6 values per source. Per pair, with s = d · w (each part), m = Im(k̂) r and
//! the charges' r², ρ, r, θ, (sn, cs), E and f:
//!
//! ```text
//! ρ₂ = ρ ρ;  ρ₃ = ρ ρ₂;  s = fma(d₂, w₂, fma(d₁, w₁, d₀ w₀))
//! e = (E cs, E sn) (undamped: (cs, sn));  u = (1 − ik̂r) e:  u_r = fma(θ, e_i, f e_r),  u_i = fma(−θ, e_r, f e_i)
//! φ:  P = s u (real moments: s_r u; complex: fma(−s_i, u_i, s_r u_r), fma(s_i, u_r, s_r u_i));  φ = fma(P, ρ₃, φ)
//! ĝ:  c_r = fma(θ, θ, −fma(m, m, 3 f)),  c_i = θ fma(2, m, 3)   (undamped: fma(θ, θ, −3), 3θ)
//!     B = (s c) ρ₂ (the complex product by fmas);  G = B e:  G_r = fma(−B_i, e_i, B_r e_r),  G_i = fma(B_i, e_r, B_r e_i)
//!     ĝₖ = fma(ρ₃, fma(G, wₖ, u dₖ), ĝₖ) per part (u dₖ the complex product by fmas)
//! Yukawa:  u = f E;  φ = fma(s u, ρ₃, φ);  c = −fma(m, m, 3 f);  G = ((s c) ρ₂) E;  ĝₖ = fma(ρ₃, fma(G, wₖ, u dₖ), ĝₖ)
//! ```
//!
//! never r⁻⁵; a pair whose points coincide adds nothing (ρ = ρ₃ = 0, every value finite). At
//! k̂ = 0 the terms are Laplace's dipole terms (s ρ³, ρ³ (dₖ − 3 s ρ² wₖ)) to rounding.
//!
//! Its contract (the record `docs/helmholtz/tasks/CH7.2b2.md`, stated before its runs: Laplace's
//! device dipole constants and the charges' slope in |k̂| r): per term and part against
//! `p2p_dipoles` in f64, the potential within (32 + 12 |k̂| r) u_T relative to
//! |d| (1 + |k̂| r) e^{−Im(k̂) r}/r² and each part of each gradient component within
//! (176 + 12 |k̂| r) u_T relative to |d| (1 + |k̂| r)² e^{−Im(k̂) r}/r³ (|d| the moment's Euclidean
//! norm), on the kernel domain for Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512.

use cubecl::prelude::*;

use crate::buffer::{DeviceFloat, DeviceSlice, DeviceSliceMut};
use crate::device::{Device, Precision};
use crate::error::KernelError;
use crate::frame;
use crate::p2p::{P2pLayout, check_rows, cube_grid};
use crate::sources::SourceKind;
use crate::view::{IndexView, LeafCoordinates, PointOffsets};

/// The shared-memory arrays of the dipole kernel's tile: the mapped triple and six moment values
/// (Re and Im of three components), the charges staged in two of them.
const DIPOLE_TILE_ARRAYS: usize = 9;

/// The path of a Helmholtz P2P call and its wavenumber (module documentation, "The two
/// paths").
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HelmholtzP2pKind {
    /// The complex path: e^{ik̂r}/r for k̂ = `k[0]` + i `k[1]` (Re k̂ ≥ 0, Im k̂ ≥ 0, finite), m
    /// `vectors` of `charges` real columns each (1: real charges; 2: complex, Re q then Im q),
    /// vector v into the output columns 2v and 2v + 1.
    Complex {
        /// k̂ = (Re, Im) in the target leaf's units, rounded to T at the launch.
        k: [f64; 2],
        /// The real columns of one vector's charges: 1 or 2.
        charges: usize,
        /// The charge vectors m, at least 1.
        vectors: usize,
    },
    /// Yukawa's real path: e^{−κ̂r}/r for κ̂ = `kappa` (≥ 0, finite), `columns` real charge
    /// columns, column v into output column v.
    Yukawa {
        /// κ̂ = Im k̂ in the target leaf's units, rounded to T at the launch.
        kappa: f64,
        /// The real charge columns w, at least 1.
        columns: usize,
    },
}

impl HelmholtzP2pKind {
    /// The real charge columns per source point: c m, or w.
    pub fn charge_columns(self) -> usize {
        match self {
            Self::Complex {
                charges, vectors, ..
            } => charges * vectors,
            Self::Yukawa { columns, .. } => columns,
        }
    }

    /// The output columns per target point: 2m, or w.
    pub fn output_columns(self) -> usize {
        match self {
            Self::Complex { vectors, .. } => 2 * vectors,
            Self::Yukawa { columns, .. } => columns,
        }
    }

    /// The cubes along z: the vectors m, or the columns w.
    fn launches(self) -> usize {
        match self {
            Self::Complex { vectors, .. } => vectors,
            Self::Yukawa { columns, .. } => columns,
        }
    }
}

/// The inputs of one level's Helmholtz P2P call ([`helmholtz_p2p`]): the near view of the
/// level, the leaves' coordinates, the leaf stores (CONVENTIONS §3.13, §3.15) and the path.
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzP2pInputs<'a, T: DeviceFloat> {
    /// Row r: the source leaves of target leaf `first_leaf + r`, in the order they are added
    /// (the plan's near view of the level, ascending, the leaf itself included).
    pub near: &'a IndexView,
    /// The leaf of row 0; rows are consecutive leaves.
    pub first_leaf: usize,
    /// The level and index of every leaf: the frames between leaves.
    pub leaves: &'a LeafCoordinates,
    /// The point offsets of the source store, by leaf.
    pub source_offsets: &'a PointOffsets,
    /// The source store: per leaf of n points, n leaf-scaled triples, then with charges per
    /// point its w = [`HelmholtzP2pKind::charge_columns`] real charges, then with dipoles per
    /// point its 3w moment values (module documentation, "Dipoles").
    pub sources: DeviceSlice<'a, T>,
    /// The point offsets of the target input and output, by leaf.
    pub target_offsets: &'a PointOffsets,
    /// The target input: per leaf of n points, n leaf-scaled triples.
    pub target_input: DeviceSlice<'a, T>,
    /// The path, its wavenumber and its columns.
    pub kind: HelmholtzP2pKind,
    /// The strengths of the source store (Helmholtz CH7.2b2): charges, dipoles or both; with
    /// dipoles the complex path has one vector.
    pub source_kind: SourceKind,
}

/// Component k of the frame centre ĉ(s|t) of leaf s seen from leaf t, exact.
#[cube]
fn frame_centre<F: Float>(leaves: &[u32], s: usize, t: usize, k: usize) -> F {
    frame::centre::<F>(
        leaves[4 * s],
        leaves[4 * s + 1 + k],
        leaves[4 * t],
        leaves[4 * t + 1 + k],
    )
}

/// The frame ratio r̂(s|t) = 2^(l_t − l_s) of leaf s seen from leaf t, exact.
#[cube]
fn frame_ratio<F: Float>(leaves: &[u32], s: usize, t: usize) -> F {
    frame::ratio::<F>(leaves[4 * s], leaves[4 * t])
}

/// The GPU layouts: one group of `group` units per target leaf, `groups` groups per cube,
/// each group staging tiles of `group` mapped sources and their charges in its region of
/// shared memory (with `plane_sync` a group is a plane, otherwise the cube). The cube at z is
/// vector z (complex path) or charge column z (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn helmholtz_tiled_kernel<F: Float>(
    row_offsets: &[u32],
    entries: &[u32],
    leaves: &[u32],
    source_offsets: &[u32],
    target_offsets: &[u32],
    sources: &[F],
    target_input: &[F],
    target_output: &mut [F],
    source_base: u32,
    input_base: u32,
    output_base: u32,
    first_leaf: u32,
    nrows: u32,
    columns: u32,
    out_columns: u32,
    k_re: f64,
    k_im: f64,
    #[comptime] group: usize,
    #[comptime] groups: usize,
    #[comptime] plane_sync: bool,
    #[comptime] gradients: bool,
    #[comptime] complex: bool,
    #[comptime] yukawa: bool,
    #[comptime] damped: bool,
) {
    let mut tile_x = Shared::<[F]>::new_slice(group * groups);
    let mut tile_y = Shared::<[F]>::new_slice(group * groups);
    let mut tile_z = Shared::<[F]>::new_slice(group * groups);
    let mut tile_a = Shared::<[F]>::new_slice(group * groups);
    let mut tile_b = Shared::<[F]>::new_slice(group * groups);
    let mut member = 0usize;
    let mut lane = UNIT_POS as usize;
    if plane_sync {
        // The plane and the lane from UNIT_POS, as Laplace's tiled kernel derives them.
        member = UNIT_POS as usize / group;
        lane = UNIT_POS as usize % group;
    }
    let cube = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let row = cube * groups + member;
    let w = columns as usize;
    let o = out_columns as usize;
    let v = CUBE_POS_Z as usize;
    // The cube's charge column (of its first part) and output column (of its real part).
    let mut q_col = v;
    let mut out_col = v;
    if !yukawa {
        out_col = 2 * v;
        if complex {
            q_col = 2 * v;
        }
    }
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    // k̂ rounded once to F (the identity in f64, the one precision of these kernels).
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let nk = -k_im;
    let tile0 = member * group;
    // The row condition is the same for every unit of a group, so every barrier below is
    // reached by all of them or by none.
    if row < nrows as usize {
        let t_leaf = first_leaf as usize + row;
        let t_first = target_offsets[t_leaf] as usize;
        let n_t = target_offsets[t_leaf + 1] as usize - t_first;
        let mut per_point = o;
        if gradients {
            per_point = 4 * o;
        }
        let chunk = output_base as usize + per_point * t_first;
        let phi_r0 = chunk + out_col * n_t;
        let phi_i0 = chunk + (out_col + 1) * n_t;
        let grad_r0 = chunk + o * n_t + 3 * out_col * n_t;
        let grad_i0 = chunk + o * n_t + 3 * (out_col + 1) * n_t;
        let in0 = input_base as usize + 3 * t_first;
        let e_first = row_offsets[row] as usize;
        let e_last = row_offsets[row + 1] as usize;
        let mut block = 0usize;
        while block < n_t {
            let t = block + lane;
            let active = t < n_t;
            let mut x0 = zero;
            let mut x1 = zero;
            let mut x2 = zero;
            let mut phi_r = zero;
            let mut phi_i = zero;
            let mut g0_r = zero;
            let mut g1_r = zero;
            let mut g2_r = zero;
            let mut g0_i = zero;
            let mut g1_i = zero;
            let mut g2_i = zero;
            if active {
                x0 = target_input[in0 + 3 * t];
                x1 = target_input[in0 + 3 * t + 1];
                x2 = target_input[in0 + 3 * t + 2];
                phi_r = target_output[phi_r0 + t];
                if !yukawa {
                    phi_i = target_output[phi_i0 + t];
                }
                if gradients {
                    g0_r = target_output[grad_r0 + 3 * t];
                    g1_r = target_output[grad_r0 + 3 * t + 1];
                    g2_r = target_output[grad_r0 + 3 * t + 2];
                    if !yukawa {
                        g0_i = target_output[grad_i0 + 3 * t];
                        g1_i = target_output[grad_i0 + 3 * t + 1];
                        g2_i = target_output[grad_i0 + 3 * t + 2];
                    }
                }
            }
            for e in e_first..e_last {
                let j = entries[e] as usize;
                let s_first = source_offsets[j] as usize;
                let n_s = source_offsets[j + 1] as usize - s_first;
                let base = source_base as usize + (3 + w) * s_first;
                let mapped = j != t_leaf;
                let c0 = frame_centre::<F>(leaves, j, t_leaf, 0usize);
                let c1 = frame_centre::<F>(leaves, j, t_leaf, 1usize);
                let c2 = frame_centre::<F>(leaves, j, t_leaf, 2usize);
                let ratio = frame_ratio::<F>(leaves, j, t_leaf);
                let mut k0 = 0usize;
                while k0 < n_s {
                    let k = k0 + lane;
                    if k < n_s {
                        let mut y0 = sources[base + 3 * k];
                        let mut y1 = sources[base + 3 * k + 1];
                        let mut y2 = sources[base + 3 * k + 2];
                        if mapped {
                            y0 = fma(ratio, y0, c0);
                            y1 = fma(ratio, y1, c1);
                            y2 = fma(ratio, y2, c2);
                        }
                        tile_x[tile0 + lane] = y0;
                        tile_y[tile0 + lane] = y1;
                        tile_z[tile0 + lane] = y2;
                        let q = base + 3 * n_s + k * w + q_col;
                        tile_a[tile0 + lane] = sources[q];
                        if complex {
                            tile_b[tile0 + lane] = sources[q + 1];
                        }
                    }
                    if plane_sync {
                        sync_plane();
                    } else {
                        sync_cube();
                    }
                    let mut count = n_s - k0;
                    if count > group {
                        count = group;
                    }
                    if active {
                        for i in 0..count {
                            let d0 = x0 - tile_x[tile0 + i];
                            let d1 = x1 - tile_y[tile0 + i];
                            let d2 = x2 - tile_z[tile0 + i];
                            let qa = tile_a[tile0 + i];
                            let r2 = fma(d2, d2, fma(d1, d1, d0 * d0));
                            let rho = select(r2 == zero, zero, r2.inverse_sqrt());
                            let r = r2 * rho;
                            if yukawa {
                                let p = qa * F::exp(nk * r);
                                if gradients {
                                    let tr = p * rho;
                                    phi_r += tr;
                                    let h = tr * fma(k_im, r, one);
                                    let a = h * (rho * rho);
                                    g0_r = fma(-a, d0, g0_r);
                                    g1_r = fma(-a, d1, g1_r);
                                    g2_r = fma(-a, d2, g2_r);
                                } else {
                                    phi_r = fma(p, rho, phi_r);
                                }
                            } else {
                                let theta = k_re * r;
                                let s = F::sin(theta);
                                let c = F::cos(theta);
                                let mut ua = qa;
                                let mut ub = zero;
                                if complex {
                                    ub = tile_b[tile0 + i];
                                }
                                let mut f = one;
                                if damped {
                                    let decay = F::exp(nk * r);
                                    ua = qa * decay;
                                    if complex {
                                        ub *= decay;
                                    }
                                    f = fma(k_im, r, one);
                                }
                                let mut pr = ua * c;
                                let mut pi = ua * s;
                                if complex {
                                    pr = fma(-ub, s, ua * c);
                                    pi = fma(ub, c, ua * s);
                                }
                                if gradients {
                                    let tr = pr * rho;
                                    let ti = pi * rho;
                                    phi_r += tr;
                                    phi_i += ti;
                                    let mut hr = fma(ti, theta, tr);
                                    let mut hi = fma(-tr, theta, ti);
                                    if damped {
                                        hr = fma(ti, theta, tr * f);
                                        hi = fma(-tr, theta, ti * f);
                                    }
                                    let rho2 = rho * rho;
                                    let ar = hr * rho2;
                                    let ai = hi * rho2;
                                    g0_r = fma(-ar, d0, g0_r);
                                    g1_r = fma(-ar, d1, g1_r);
                                    g2_r = fma(-ar, d2, g2_r);
                                    g0_i = fma(-ai, d0, g0_i);
                                    g1_i = fma(-ai, d1, g1_i);
                                    g2_i = fma(-ai, d2, g2_i);
                                } else {
                                    phi_r = fma(pr, rho, phi_r);
                                    phi_i = fma(pi, rho, phi_i);
                                }
                            }
                        }
                    }
                    if plane_sync {
                        sync_plane();
                    } else {
                        sync_cube();
                    }
                    k0 += group;
                }
            }
            if active {
                target_output[phi_r0 + t] = phi_r;
                if !yukawa {
                    target_output[phi_i0 + t] = phi_i;
                }
                if gradients {
                    target_output[grad_r0 + 3 * t] = g0_r;
                    target_output[grad_r0 + 3 * t + 1] = g1_r;
                    target_output[grad_r0 + 3 * t + 2] = g2_r;
                    if !yukawa {
                        target_output[grad_i0 + 3 * t] = g0_i;
                        target_output[grad_i0 + 3 * t + 1] = g1_i;
                        target_output[grad_i0 + 3 * t + 2] = g2_i;
                    }
                }
            }
            block += group;
        }
    }
}

/// The GPU layouts with dipole sources (Helmholtz CH7.2b2; module documentation, "Dipoles"): the
/// groups, tiles and order of [`helmholtz_tiled_kernel`], per entry of a row first the leaf's
/// charges (if `charges`: that kernel's charge stage operation for operation, in the same tile
/// arrays) and then its moments, staged as the mapped ŷ and the mapped moment r̂ d̂ (d̂ itself for
/// the leaf itself): Re d̂ in `tile_a`–`tile_c`, with `complex` Im d̂ in `tile_d`–`tile_f`. The cube
/// at z is the one vector's (complex path) or charge column z's (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn helmholtz_dipole_tiled_kernel<F: Float>(
    row_offsets: &[u32],
    entries: &[u32],
    leaves: &[u32],
    source_offsets: &[u32],
    target_offsets: &[u32],
    sources: &[F],
    target_input: &[F],
    target_output: &mut [F],
    source_base: u32,
    input_base: u32,
    output_base: u32,
    first_leaf: u32,
    nrows: u32,
    columns: u32,
    out_columns: u32,
    k_re: f64,
    k_im: f64,
    #[comptime] group: usize,
    #[comptime] groups: usize,
    #[comptime] plane_sync: bool,
    #[comptime] gradients: bool,
    #[comptime] complex: bool,
    #[comptime] yukawa: bool,
    #[comptime] damped: bool,
    #[comptime] charges: bool,
) {
    let mut tile_x = Shared::<[F]>::new_slice(group * groups);
    let mut tile_y = Shared::<[F]>::new_slice(group * groups);
    let mut tile_z = Shared::<[F]>::new_slice(group * groups);
    // The charges (a, b), and then the moments' components (Re in a–c, Im in d–f).
    let mut tile_a = Shared::<[F]>::new_slice(group * groups);
    let mut tile_b = Shared::<[F]>::new_slice(group * groups);
    let mut tile_c = Shared::<[F]>::new_slice(group * groups);
    let mut tile_d = Shared::<[F]>::new_slice(group * groups);
    let mut tile_e = Shared::<[F]>::new_slice(group * groups);
    let mut tile_f = Shared::<[F]>::new_slice(group * groups);
    let mut member = 0usize;
    let mut lane = UNIT_POS as usize;
    if plane_sync {
        // The plane and the lane from UNIT_POS, as Laplace's tiled kernel derives them.
        member = UNIT_POS as usize / group;
        lane = UNIT_POS as usize % group;
    }
    let cube = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let row = cube * groups + member;
    let w = columns as usize;
    let o = out_columns as usize;
    let v = CUBE_POS_Z as usize;
    // The cube's charge column (of its first part), output column (of its real part) and moment
    // column within a point's 3w moment values (of its first part).
    let mut q_col = v;
    let mut out_col = v;
    let mut d_col = v;
    if !yukawa {
        out_col = 2 * v;
        d_col = 0usize;
        if complex {
            q_col = 2 * v;
        }
    }
    // Values per source point: the triple, the w charges (if any) and the 3w moment values.
    let mut charge_values = 0usize;
    if charges {
        charge_values = w;
    }
    let point_size = 3 + charge_values + 3 * w;
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let two = F::new(2.0f32);
    let three = F::new(3.0f32);
    // k̂ rounded once to F (the identity in f64, the one precision of these kernels).
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let nk = -k_im;
    let tile0 = member * group;
    // The row condition is the same for every unit of a group, so every barrier below is
    // reached by all of them or by none.
    if row < nrows as usize {
        let t_leaf = first_leaf as usize + row;
        let t_first = target_offsets[t_leaf] as usize;
        let n_t = target_offsets[t_leaf + 1] as usize - t_first;
        let mut per_point = o;
        if gradients {
            per_point = 4 * o;
        }
        let chunk = output_base as usize + per_point * t_first;
        let phi_r0 = chunk + out_col * n_t;
        let phi_i0 = chunk + (out_col + 1) * n_t;
        let grad_r0 = chunk + o * n_t + 3 * out_col * n_t;
        let grad_i0 = chunk + o * n_t + 3 * (out_col + 1) * n_t;
        let in0 = input_base as usize + 3 * t_first;
        let e_first = row_offsets[row] as usize;
        let e_last = row_offsets[row + 1] as usize;
        let mut block = 0usize;
        while block < n_t {
            let t = block + lane;
            let active = t < n_t;
            let mut x0 = zero;
            let mut x1 = zero;
            let mut x2 = zero;
            let mut phi_r = zero;
            let mut phi_i = zero;
            let mut g0_r = zero;
            let mut g1_r = zero;
            let mut g2_r = zero;
            let mut g0_i = zero;
            let mut g1_i = zero;
            let mut g2_i = zero;
            if active {
                x0 = target_input[in0 + 3 * t];
                x1 = target_input[in0 + 3 * t + 1];
                x2 = target_input[in0 + 3 * t + 2];
                phi_r = target_output[phi_r0 + t];
                if !yukawa {
                    phi_i = target_output[phi_i0 + t];
                }
                if gradients {
                    g0_r = target_output[grad_r0 + 3 * t];
                    g1_r = target_output[grad_r0 + 3 * t + 1];
                    g2_r = target_output[grad_r0 + 3 * t + 2];
                    if !yukawa {
                        g0_i = target_output[grad_i0 + 3 * t];
                        g1_i = target_output[grad_i0 + 3 * t + 1];
                        g2_i = target_output[grad_i0 + 3 * t + 2];
                    }
                }
            }
            for e in e_first..e_last {
                let j = entries[e] as usize;
                let s_first = source_offsets[j] as usize;
                let n_s = source_offsets[j + 1] as usize - s_first;
                let base = source_base as usize + point_size * s_first;
                let moments = base + 3 * n_s + charge_values * n_s;
                let mapped = j != t_leaf;
                let c0 = frame_centre::<F>(leaves, j, t_leaf, 0usize);
                let c1 = frame_centre::<F>(leaves, j, t_leaf, 1usize);
                let c2 = frame_centre::<F>(leaves, j, t_leaf, 2usize);
                let ratio = frame_ratio::<F>(leaves, j, t_leaf);
                // The charges of the leaf: the charge stage of `helmholtz_tiled_kernel`.
                if charges {
                    let mut k0 = 0usize;
                    while k0 < n_s {
                        let k = k0 + lane;
                        if k < n_s {
                            let mut y0 = sources[base + 3 * k];
                            let mut y1 = sources[base + 3 * k + 1];
                            let mut y2 = sources[base + 3 * k + 2];
                            if mapped {
                                y0 = fma(ratio, y0, c0);
                                y1 = fma(ratio, y1, c1);
                                y2 = fma(ratio, y2, c2);
                            }
                            tile_x[tile0 + lane] = y0;
                            tile_y[tile0 + lane] = y1;
                            tile_z[tile0 + lane] = y2;
                            let q = base + 3 * n_s + k * w + q_col;
                            tile_a[tile0 + lane] = sources[q];
                            if complex {
                                tile_b[tile0 + lane] = sources[q + 1];
                            }
                        }
                        if plane_sync {
                            sync_plane();
                        } else {
                            sync_cube();
                        }
                        let mut count = n_s - k0;
                        if count > group {
                            count = group;
                        }
                        if active {
                            for i in 0..count {
                                let d0 = x0 - tile_x[tile0 + i];
                                let d1 = x1 - tile_y[tile0 + i];
                                let d2 = x2 - tile_z[tile0 + i];
                                let qa = tile_a[tile0 + i];
                                let r2 = fma(d2, d2, fma(d1, d1, d0 * d0));
                                let rho = select(r2 == zero, zero, r2.inverse_sqrt());
                                let r = r2 * rho;
                                if yukawa {
                                    let p = qa * F::exp(nk * r);
                                    if gradients {
                                        let tr = p * rho;
                                        phi_r += tr;
                                        let h = tr * fma(k_im, r, one);
                                        let a = h * (rho * rho);
                                        g0_r = fma(-a, d0, g0_r);
                                        g1_r = fma(-a, d1, g1_r);
                                        g2_r = fma(-a, d2, g2_r);
                                    } else {
                                        phi_r = fma(p, rho, phi_r);
                                    }
                                } else {
                                    let theta = k_re * r;
                                    let s = F::sin(theta);
                                    let c = F::cos(theta);
                                    let mut ua = qa;
                                    let mut ub = zero;
                                    if complex {
                                        ub = tile_b[tile0 + i];
                                    }
                                    let mut f = one;
                                    if damped {
                                        let decay = F::exp(nk * r);
                                        ua = qa * decay;
                                        if complex {
                                            ub *= decay;
                                        }
                                        f = fma(k_im, r, one);
                                    }
                                    let mut pr = ua * c;
                                    let mut pi = ua * s;
                                    if complex {
                                        pr = fma(-ub, s, ua * c);
                                        pi = fma(ub, c, ua * s);
                                    }
                                    if gradients {
                                        let tr = pr * rho;
                                        let ti = pi * rho;
                                        phi_r += tr;
                                        phi_i += ti;
                                        let mut hr = fma(ti, theta, tr);
                                        let mut hi = fma(-tr, theta, ti);
                                        if damped {
                                            hr = fma(ti, theta, tr * f);
                                            hi = fma(-tr, theta, ti * f);
                                        }
                                        let rho2 = rho * rho;
                                        let ar = hr * rho2;
                                        let ai = hi * rho2;
                                        g0_r = fma(-ar, d0, g0_r);
                                        g1_r = fma(-ar, d1, g1_r);
                                        g2_r = fma(-ar, d2, g2_r);
                                        g0_i = fma(-ai, d0, g0_i);
                                        g1_i = fma(-ai, d1, g1_i);
                                        g2_i = fma(-ai, d2, g2_i);
                                    } else {
                                        phi_r = fma(pr, rho, phi_r);
                                        phi_i = fma(pi, rho, phi_i);
                                    }
                                }
                            }
                        }
                        if plane_sync {
                            sync_plane();
                        } else {
                            sync_cube();
                        }
                        k0 += group;
                    }
                }
                // The moments of the leaf.
                let mut k0 = 0usize;
                while k0 < n_s {
                    let k = k0 + lane;
                    if k < n_s {
                        let mut y0 = sources[base + 3 * k];
                        let mut y1 = sources[base + 3 * k + 1];
                        let mut y2 = sources[base + 3 * k + 2];
                        let m0 = moments + 3 * w * k + d_col;
                        let mut e0 = sources[m0];
                        let mut e1 = sources[m0 + w];
                        let mut e2 = sources[m0 + 2 * w];
                        let mut e3 = zero;
                        let mut e4 = zero;
                        let mut e5 = zero;
                        if complex {
                            e3 = sources[m0 + 1];
                            e4 = sources[m0 + w + 1];
                            e5 = sources[m0 + 2 * w + 1];
                        }
                        if mapped {
                            y0 = fma(ratio, y0, c0);
                            y1 = fma(ratio, y1, c1);
                            y2 = fma(ratio, y2, c2);
                            // r̂ d̂: a power of two times d̂, exact (CONVENTIONS §3.13).
                            e0 = ratio * e0;
                            e1 = ratio * e1;
                            e2 = ratio * e2;
                            if complex {
                                e3 = ratio * e3;
                                e4 = ratio * e4;
                                e5 = ratio * e5;
                            }
                        }
                        tile_x[tile0 + lane] = y0;
                        tile_y[tile0 + lane] = y1;
                        tile_z[tile0 + lane] = y2;
                        tile_a[tile0 + lane] = e0;
                        tile_b[tile0 + lane] = e1;
                        tile_c[tile0 + lane] = e2;
                        if complex {
                            tile_d[tile0 + lane] = e3;
                            tile_e[tile0 + lane] = e4;
                            tile_f[tile0 + lane] = e5;
                        }
                    }
                    if plane_sync {
                        sync_plane();
                    } else {
                        sync_cube();
                    }
                    let mut count = n_s - k0;
                    if count > group {
                        count = group;
                    }
                    if active {
                        for i in 0..count {
                            let w0 = x0 - tile_x[tile0 + i];
                            let w1 = x1 - tile_y[tile0 + i];
                            let w2 = x2 - tile_z[tile0 + i];
                            let dr0 = tile_a[tile0 + i];
                            let dr1 = tile_b[tile0 + i];
                            let dr2 = tile_c[tile0 + i];
                            let r2 = fma(w2, w2, fma(w1, w1, w0 * w0));
                            let rho = select(r2 == zero, zero, r2.inverse_sqrt());
                            let r = r2 * rho;
                            let rho2 = rho * rho;
                            let rho3 = rho * rho2;
                            let sr = fma(dr2, w2, fma(dr1, w1, dr0 * w0));
                            if yukawa {
                                let decay = F::exp(nk * r);
                                let f = fma(k_im, r, one);
                                let u = f * decay;
                                phi_r = fma(sr * u, rho3, phi_r);
                                if gradients {
                                    let m = k_im * r;
                                    let c = -fma(m, m, three * f);
                                    let g = ((sr * c) * rho2) * decay;
                                    g0_r = fma(rho3, fma(g, w0, u * dr0), g0_r);
                                    g1_r = fma(rho3, fma(g, w1, u * dr1), g1_r);
                                    g2_r = fma(rho3, fma(g, w2, u * dr2), g2_r);
                                }
                            } else {
                                let theta = k_re * r;
                                let sn = F::sin(theta);
                                let cs = F::cos(theta);
                                // e = e^{ik̂r} and u = (1 − ik̂r) e.
                                let mut er = cs;
                                let mut ei = sn;
                                let mut f = one;
                                if damped {
                                    let decay = F::exp(nk * r);
                                    er = decay * cs;
                                    ei = decay * sn;
                                    f = fma(k_im, r, one);
                                }
                                let mut ur = fma(theta, ei, er);
                                let mut ui = fma(-theta, er, ei);
                                if damped {
                                    ur = fma(theta, ei, f * er);
                                    ui = fma(-theta, er, f * ei);
                                }
                                let mut di0 = zero;
                                let mut di1 = zero;
                                let mut di2 = zero;
                                let mut si = zero;
                                if complex {
                                    di0 = tile_d[tile0 + i];
                                    di1 = tile_e[tile0 + i];
                                    di2 = tile_f[tile0 + i];
                                    si = fma(di2, w2, fma(di1, w1, di0 * w0));
                                }
                                // φ += (s u) ρ³.
                                let mut pr = sr * ur;
                                let mut pi = sr * ui;
                                if complex {
                                    pr = fma(-si, ui, sr * ur);
                                    pi = fma(si, ur, sr * ui);
                                }
                                phi_r = fma(pr, rho3, phi_r);
                                phi_i = fma(pi, rho3, phi_i);
                                if gradients {
                                    // c = k̂²r² − 3 + 3ik̂r.
                                    let mut cr = fma(theta, theta, -three);
                                    let mut ci = three * theta;
                                    if damped {
                                        let m = k_im * r;
                                        cr = fma(theta, theta, -fma(m, m, three * f));
                                        ci = theta * fma(two, m, three);
                                    }
                                    // G = ((s c) ρ²) e.
                                    let mut scr = sr * cr;
                                    let mut sci = sr * ci;
                                    if complex {
                                        scr = fma(-si, ci, sr * cr);
                                        sci = fma(si, cr, sr * ci);
                                    }
                                    let br = scr * rho2;
                                    let bi = sci * rho2;
                                    let gr = fma(-bi, ei, br * er);
                                    let gi = fma(bi, er, br * ei);
                                    // u dₖ.
                                    let mut a0r = ur * dr0;
                                    let mut a1r = ur * dr1;
                                    let mut a2r = ur * dr2;
                                    let mut a0i = ui * dr0;
                                    let mut a1i = ui * dr1;
                                    let mut a2i = ui * dr2;
                                    if complex {
                                        a0r = fma(-ui, di0, ur * dr0);
                                        a1r = fma(-ui, di1, ur * dr1);
                                        a2r = fma(-ui, di2, ur * dr2);
                                        a0i = fma(ui, dr0, ur * di0);
                                        a1i = fma(ui, dr1, ur * di1);
                                        a2i = fma(ui, dr2, ur * di2);
                                    }
                                    g0_r = fma(rho3, fma(gr, w0, a0r), g0_r);
                                    g1_r = fma(rho3, fma(gr, w1, a1r), g1_r);
                                    g2_r = fma(rho3, fma(gr, w2, a2r), g2_r);
                                    g0_i = fma(rho3, fma(gi, w0, a0i), g0_i);
                                    g1_i = fma(rho3, fma(gi, w1, a1i), g1_i);
                                    g2_i = fma(rho3, fma(gi, w2, a2i), g2_i);
                                }
                            }
                        }
                    }
                    if plane_sync {
                        sync_plane();
                    } else {
                        sync_cube();
                    }
                    k0 += group;
                }
            }
            if active {
                target_output[phi_r0 + t] = phi_r;
                if !yukawa {
                    target_output[phi_i0 + t] = phi_i;
                }
                if gradients {
                    target_output[grad_r0 + 3 * t] = g0_r;
                    target_output[grad_r0 + 3 * t + 1] = g1_r;
                    target_output[grad_r0 + 3 * t + 2] = g2_r;
                    if !yukawa {
                        target_output[grad_i0 + 3 * t] = g0_i;
                        target_output[grad_i0 + 3 * t + 1] = g1_i;
                        target_output[grad_i0 + 3 * t + 2] = g2_i;
                    }
                }
            }
            block += group;
        }
    }
}

/// One level's Helmholtz P2P: adds the near field of the rows of `inputs.near` into
/// `target_output` (module documentation), in `layout`, with gradients if `gradients`.
/// `target_output` is the target output store: per leaf of n points, o n values (o the
/// [`HelmholtzP2pKind::output_columns`]), or with gradients the o n potentials and then o n
/// triples. One launch, whose cubes along z are the vectors (or Yukawa's columns); a call
/// without rows or entries launches nothing. It allocates nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f32 (f64 only at H7's close);
/// [`KernelError::UnsupportedLayout`] for [`P2pLayout::Cpu`] (the Helmholtz kernels have the
/// GPU layouts only) or a layout the device cannot run with tiles of 3 + c values per source
/// (checked as Laplace's dipole tiles of 6, [`P2pLayout::check_sources`]), with dipoles 9.
///
/// # Panics
///
/// If the rows exceed the target leaves or the leaf coordinates, an entry addresses no leaf of
/// the source offsets or the coordinates, the path has no columns, other than one or two charge
/// columns per vector on the complex path, more than one vector with dipoles on the complex
/// path, k̂ is not finite or has a negative part, or a store does not hold its values: 3 + w
/// (charges), 3 + 3w (dipoles) or 3 + 4w (both) per source point (w the charge columns), 3 per
/// target point, and o (4 o with gradients) per target point in the output.
pub fn helmholtz_p2p<T: DeviceFloat>(
    device: &mut Device,
    layout: P2pLayout,
    gradients: bool,
    inputs: &HelmholtzP2pInputs<'_, T>,
    target_output: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzP2pInputs {
        near,
        first_leaf,
        leaves,
        source_offsets,
        sources,
        target_offsets,
        target_input,
        kind,
        source_kind,
    } = *inputs;
    for owner in [
        source_offsets.buffer().as_slice().device(),
        target_offsets.buffer().as_slice().device(),
        sources.device(),
        target_input.device(),
        target_output.device(),
    ] {
        device.check_owner(owner)?;
    }
    if T::FLOAT != Precision::F64 {
        return Err(KernelError::UnsupportedPrecision {
            backend: device.backend(),
            precision: T::FLOAT,
        });
    }
    if let P2pLayout::Cpu { .. } = layout {
        return Err(KernelError::UnsupportedLayout {
            layout: layout.to_string(),
            reason: "the Helmholtz P2P has the GPU layouts only".to_owned(),
        });
    }
    let nrows = check_rows(device, near, first_leaf, leaves, target_offsets.nleaves())?;
    // The tile holds 3 + c ≤ 5 values per source: checked as the dipole tile's 6; with dipoles
    // 3 + 6, checked below.
    layout.check_sources(device.info(), T::FLOAT, SourceKind::Dipoles)?;
    let info = device.info().clone();
    let (group, groups, plane_sync) = match layout {
        P2pLayout::Cube { units } => (units as usize, 1usize, false),
        P2pLayout::Plane { planes } => (info.plane_size.0 as usize, planes as usize, true),
        P2pLayout::Cpu { .. } => unreachable!("refused above"),
    };
    let shared = DIPOLE_TILE_ARRAYS * group * groups * size_of::<T>();
    if source_kind.has_dipoles() && shared > info.max_shared_memory {
        return Err(KernelError::UnsupportedLayout {
            layout: layout.to_string(),
            reason: format!(
                "{shared} B of shared memory for the dipole tiles, the device has {}",
                info.max_shared_memory
            ),
        });
    }
    assert!(
        near.is_empty() || near.entries().bound() <= source_offsets.nleaves() as u64,
        "helmholtz_p2p: near entries up to {} for {} source leaves",
        near.entries().bound().saturating_sub(1),
        source_offsets.nleaves()
    );
    let (k_re, k_im, complex, yukawa) = match kind {
        HelmholtzP2pKind::Complex {
            k,
            charges,
            vectors,
        } => {
            assert!(vectors > 0, "helmholtz_p2p: at least one charge vector");
            assert!(
                charges == 1 || charges == 2,
                "helmholtz_p2p: 1 or 2 charge columns per vector, got {charges}"
            );
            assert!(
                vectors == 1 || !source_kind.has_dipoles(),
                "helmholtz_p2p: {source_kind} with {vectors} vectors: dipoles carry one set of strengths"
            );
            (k[0], k[1], charges == 2, false)
        }
        HelmholtzP2pKind::Yukawa { kappa, columns } => {
            assert!(columns > 0, "helmholtz_p2p: at least one charge column");
            (0.0, kappa, false, true)
        }
    };
    assert!(
        k_re.is_finite() && k_im.is_finite() && k_re >= 0.0 && k_im >= 0.0,
        "helmholtz_p2p: k̂ = {k_re} + {k_im}i outside Re k ≥ 0, Im k ≥ 0"
    );
    let w = kind.charge_columns();
    let o = kind.output_columns();
    let per_point = o * if gradients { 4 } else { 1 };
    let charge_values = if source_kind.has_charges() { w } else { 0 };
    let point_size = 3 + charge_values + if source_kind.has_dipoles() { 3 * w } else { 0 };
    assert_eq!(
        sources.len(),
        point_size * source_offsets.total(),
        "helmholtz_p2p: the source store holds {point_size} values per point ({source_kind})"
    );
    assert_eq!(
        target_input.len(),
        3 * target_offsets.total(),
        "helmholtz_p2p: the target input holds 3 values per point"
    );
    assert_eq!(
        target_output.len(),
        per_point * target_offsets.total(),
        "helmholtz_p2p: the target output holds {per_point} values per point"
    );
    if nrows == 0 || near.is_empty() {
        return Ok(());
    }
    let (cubes_x, cubes_y) = cube_grid(&info, nrows.div_ceil(groups));
    let launches = u32::try_from(kind.launches()).expect("the vectors fit in u32");
    let (ro, ro_len) = near.row_offsets().binding();
    let (en, en_len) = near.entries().binding();
    let (lv, lv_len) = leaves.buffer().as_slice().binding();
    let (so, so_len) = source_offsets.buffer().as_slice().binding();
    let (to, to_len) = target_offsets.buffer().as_slice().binding();
    let (sh, sh_len) = sources.binding();
    let (ih, ih_len) = target_input.binding();
    let (oh, oh_len) = target_output.binding();
    let client = device.client().clone();
    let damped = !yukawa && k_im > 0.0;
    if source_kind.has_dipoles() {
        // SAFETY: as the charge launch's below, with the source store's point size
        // p = 3 + q w + 3w (q = 1 with charges, asserted against its length) and P_j the leaf's
        // first point: the charges (if any) at base + p P_j + 3 n + k w + q_col (+ 1), the
        // moments at base + p P_j + 3 n + q w n + 3w k + w a + d_col (+ 1 for complex moments) with a < 3 and d_col = v < w on Yukawa's path
        // (v below the z extent w), d_col = 0 and d_col + 1 < c = w on the complex path, so below
        // the leaf's 3 n + q w n + 3w n values. Shared memory holds group · groups values per
        // array (9 arrays, checked against the device above), and a unit touches its group's
        // region only. Rows at or past nrows do nothing.
        unsafe {
            helmholtz_dipole_tiled_kernel::launch_unchecked::<T>(
                &client,
                CubeCount::Static(cubes_x, cubes_y, launches),
                CubeDim::new_1d((group * groups) as u32),
                BufferArg::from_raw_parts(ro, ro_len),
                BufferArg::from_raw_parts(en, en_len),
                BufferArg::from_raw_parts(lv, lv_len),
                BufferArg::from_raw_parts(so, so_len),
                BufferArg::from_raw_parts(to, to_len),
                BufferArg::from_raw_parts(sh, sh_len),
                BufferArg::from_raw_parts(ih, ih_len),
                BufferArg::from_raw_parts(oh, oh_len),
                sources.offset() as u32,
                target_input.offset() as u32,
                target_output.offset() as u32,
                first_leaf as u32,
                nrows as u32,
                w as u32,
                o as u32,
                k_re,
                k_im,
                group,
                groups,
                plane_sync,
                gradients,
                complex,
                yukawa,
                damped,
                source_kind.has_charges(),
            );
        }
        device.count_launch();
        return Ok(());
    }
    // SAFETY: every handle is a whole buffer with its element count, as `from_raw_parts`
    // requires. The kernel reads row offsets r and r + 1 of rows r < nrows (the view has
    // nrows + 1, validated CSR) and their entries, each below the bounds checked above: the
    // leaf coordinates at 4 j + c, the source offsets at j and j + 1, the target offsets at
    // first_leaf + r + 1 ≤ nleaves. Offsets are validated CSR (`PointOffsets`), so each leaf's
    // chunk lies within its store, whose length was asserted against the totals: sources at
    // base + (3 + w) P_j + 3 n + k w + q_col (+ 1 for complex charges), where the cube's charge
    // columns lie below w (q_col = c v + a with v below the z extent m, a < c, so below c m = w;
    // on Yukawa's path q_col = v < w), target output at
    // base + per_point P_t plus the cube's output columns below o (out_col + 1 < o on the
    // complex path, out_col < o on Yukawa's). Shared memory holds group · groups values per
    // array, and a unit touches its group's region only. Rows at or past nrows do nothing.
    unsafe {
        helmholtz_tiled_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d((group * groups) as u32),
            BufferArg::from_raw_parts(ro, ro_len),
            BufferArg::from_raw_parts(en, en_len),
            BufferArg::from_raw_parts(lv, lv_len),
            BufferArg::from_raw_parts(so, so_len),
            BufferArg::from_raw_parts(to, to_len),
            BufferArg::from_raw_parts(sh, sh_len),
            BufferArg::from_raw_parts(ih, ih_len),
            BufferArg::from_raw_parts(oh, oh_len),
            sources.offset() as u32,
            target_input.offset() as u32,
            target_output.offset() as u32,
            first_leaf as u32,
            nrows as u32,
            w as u32,
            o as u32,
            k_re,
            k_im,
            group,
            groups,
            plane_sync,
            gradients,
            complex,
            yukawa,
            // Yukawa's path never reads it: one variant per gradient setting there.
            damped,
        );
    }
    device.count_launch();
    Ok(())
}
