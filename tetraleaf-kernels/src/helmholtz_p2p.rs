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
//! H9.G, decision 7): f32 is refused; its contract is the roadmap's CH7.7. Dipole sources are
//! the roadmap's CH7.2b2.

use cubecl::prelude::*;

use crate::buffer::{DeviceFloat, DeviceSlice, DeviceSliceMut};
use crate::device::{Device, Precision};
use crate::error::KernelError;
use crate::frame;
use crate::p2p::{P2pLayout, check_rows, cube_grid};
use crate::sources::SourceKind;
use crate::view::{IndexView, LeafCoordinates, PointOffsets};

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
    /// The source store: per leaf of n points, n leaf-scaled triples, then per point its
    /// [`HelmholtzP2pKind::charge_columns`] real charges.
    pub sources: DeviceSlice<'a, T>,
    /// The point offsets of the target input and output, by leaf.
    pub target_offsets: &'a PointOffsets,
    /// The target input: per leaf of n points, n leaf-scaled triples.
    pub target_input: DeviceSlice<'a, T>,
    /// The path, its wavenumber and its columns.
    pub kind: HelmholtzP2pKind,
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
/// (checked as Laplace's dipole tiles of 6, [`P2pLayout::check_sources`]).
///
/// # Panics
///
/// If the rows exceed the target leaves or the leaf coordinates, an entry addresses no leaf of
/// the source offsets or the coordinates, the path has no columns, other than one or two charge
/// columns per vector on the complex path, k̂ is not finite or
/// has a negative part, or a store does not hold its values: 3 + (charge columns) per source
/// point, 3 per target point, and o (4 o with gradients) per target point in the output.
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
    // The tile holds 3 + c ≤ 5 values per source: checked as the dipole tile's 6.
    layout.check_sources(device.info(), T::FLOAT, SourceKind::Dipoles)?;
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
    assert_eq!(
        sources.len(),
        (3 + w) * source_offsets.total(),
        "helmholtz_p2p: the source store holds {} values per point",
        3 + w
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
    let info = device.info().clone();
    let (group, groups, plane_sync) = match layout {
        P2pLayout::Cube { units } => (units as usize, 1usize, false),
        P2pLayout::Plane { planes } => (info.plane_size.0 as usize, planes as usize, true),
        P2pLayout::Cpu { .. } => unreachable!("refused above"),
    };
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
            !yukawa && k_im > 0.0,
        );
    }
    device.count_launch();
    Ok(())
}
