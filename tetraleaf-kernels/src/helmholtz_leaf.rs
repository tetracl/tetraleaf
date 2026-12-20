//! The device leaf operators of the Helmholtz family: P2M and L2P (Helmholtz CH7.3a), a box's
//! stored multipole from its leaf's points and a box's stored local at its leaf's targets, and P2L
//! and M2P (Helmholtz CH7.3b, "P2L and M2P" below), with dipole sources in P2M and P2L (Helmholtz
//! CH7.3c, "Dipoles" below), for complex
//! k (the complex path, real or complex charges) and Yukawa (k = iκ, the real path), in f32 or f64, on
//! the GPU layout [`LeafLayout::Cube`] (CONVENTIONS §3.13, "Device kernels", and §3.15, "Radial
//! functions and scaling", "Storage" and "Angular basis"; docs/design/helmholtz-fmm-proposal.md
//! §6.5, "Leaf operators").
//!
//! # What each operator computes
//!
//! Every call covers one level, in the units of its boxes (the box's own frame, centre 0 and
//! half-width 1: the leaf-scaled points of CONVENTIONS §3.13), with the level's k̂, power scale s
//! and damping β of the stored form (`tetraleaf_ref::helmholtz::Level`), and adds into its
//! output:
//!
//! ```text
//! P2M   M̂ₙᵐ += Σⱼ qⱼ ĵₙ(k̂ρⱼ) e^{Im(k̂)ρⱼ − β} Yₙᵐ(ρ̂ⱼ)        (Yukawa: îₙ(κ̂ρⱼ) e^{κ̂ρⱼ − β})
//! L2P   φ̃   += Σ L̂ₙᵐ ĵₙ(k̂|v|) e^{Im(k̂)|v| − β} Yₙᵐ(v̂)       (Yukawa: îₙ(κ̂|v|) e^{κ̂|v| − β})
//! ```
//!
//! and with gradients L2P also adds ∇φ̃, `tetraleaf_ref::helmholtz::leaf::{p2m, l2p}` and their
//! `_yukawa` forms. [`helmholtz_p2m`]'s row t is box t of the level, its entries the leaves whose
//! points it takes (the box's own leaf); [`helmholtz_l2p`]'s row r is the target leaf
//! `first_leaf + r`, its entries the boxes whose locals it evaluates (the leaf's own box).
//!
//! # Storage ([`HelmholtzLeafKind`])
//!
//! As `tetraleaf-exec`'s densities lay them out. On the complex path m charge vectors of c real
//! columns (c = 1 real, 2 complex: Re q, Im q), point-major in the source chunk (point j, vector
//! v, part a at 3n + j c m + c v + a); a box holds m expansions one after the other, a multipole
//! of 1 plane (real k with real charges: the imaginary plane is zero) or 2, a local of 2 planes
//! (real, then imaginary); vector v of L2P adds into the output columns 2v and 2v + 1. On Yukawa's
//! path w real charge columns (point j, column v at 3n + j w + v), one real plane per column, and
//! column v of L2P adds into output column v. A plane holds (q + 1)² coefficients in the layout
//! idx(n, m) = n² + n + m of §3.6, of which a call at degree p ≤ q reads or adds the first
//! (p + 1)² (`PlaneWaveRaise::M2l`'s first degrees). The target output is the P2P's: the o
//! columns' potentials, then their gradients (CONVENTIONS §3.13, "Several charge vectors").
//!
//! # Routines
//!
//! The kernels implement these `tetraleaf-math` routines in the working precision.
//!
//! - ĵₙ of complex z: `radial::bessel_j`'s Miller ratios from its start order (the forward test of
//!   growth 10²⁰ per point), ĵ₀ and ĵ₁ by its power series below |z| = 0.5 and its closed forms
//!   above (with CubeCL's `sin`, `cos` and `exp`, adopted at CH7.2b1), and its derivatives;
//! - îₙ of real x: `radial::modified_i`'s, with î₀ = (1 − e^{−2x})/(2x) above x = 0.5 (no
//!   cancellation there; CubeCL has no `expm1`);
//! - the harmonics: `orthonormal::leaf`'s plain recurrence per order, Q̄ₙᵐ from the diagonal
//!   Q̄ₘᵐ = dₘ sin θ Q̄ₘ₋₁ᵐ⁻¹ (flushed below τ = 2⁻⁹⁰⁰), its coefficients formed in the kernel from
//!   integers by correctly rounded `sqrt` and division as the host forms them, cos mφ and sin mφ
//!   by the recursion of (x + iy)/ρ, the directions with the 2⁶⁰⁰ scale next to the z-axis and the
//!   centre, and for L2P's gradient the derivative columns Uₙᵐ = Q̄ₙᵐ / sin θ and ∂θ Q̄ₙᵐ; no
//!   trigonometric call in the harmonics (CONVENTIONS §3.5).
//!
//! The products are the reference's in its order (q e, then ĵₙ, then Yₙᵐ; for L2P the per-degree
//! sums over the orders, then the degree loop, then e), ρ is the `sqrt` of the squares (the
//! reference's `hypot`), and any lone a · b ± c may be fused by cubecl-opt (§3.13). So the
//! values agree with the reference to the contracts of `tetraleaf_tables::helmholtz::leaf` (per
//! term for P2M, per target for L2P), the host batched kernels', not bit for bit.
//!
//! # P2L and M2P
//!
//! [`helmholtz_p2l`] adds the stored local of the points of each row's X-list leaves (on the level
//! above) and [`helmholtz_m2p`] the potential and gradient of each row's W-list multipoles (on the
//! level below) at its targets, as the host's operator calls `tetraleaf_ref::helmholtz::leaf`:
//!
//! ```text
//! P2L   L̂ₙᵐ += 4π ik̂ Σⱼ qⱼ r̂ ĥₙ(k̂ρⱼ) e^{β − Im(k̂)ρⱼ} Yₙᵐ(ρ̂ⱼ),   ρⱼ = uⱼ − ĉ(t|s), in the leaf's units
//! M2P   φ̃   += 4π ik̂ Σ M̂ₙᵐ ĥₙ(k̂|v|) e^{β − Im(k̂)|v|} Yₙᵐ(v̂),     v = x − ĉ(s|t), in the leaf's units
//! ```
//!
//! (Yukawa: k̂ₙ, κ̂ and 4πκ̂), with r̂ = r̂(t|s) and the level of `Level::new(k̂, 1/2)`: k̂, s and β are
//! the leaf's, passed per call, and every entry lies one level from its row. The frames are exact,
//! formed in the kernel from the integer coordinates ([`BoxCoordinates`], [`LeafCoordinates`];
//! CONVENTIONS §3.13, "Relative frames"), and the charges times r̂ are exact. ĥₙ and k̂ₙ are
//! `radial::hankel_h`'s and `radial::modified_k`'s upward recursions from their closed forms; a
//! one-plane multipole is read with a zero imaginary plane. P2L has P2M's layout (each entry's points
//! staged tile by tile), M2P L2P's (each target adds its entries in row order). The host has no
//! batched kernel for either; the contract is docs/helmholtz/tasks/CH7.3b.md's, of the form above.
//!
//! # Dipoles
//!
//! With dipole sources (Helmholtz CH7.3c; [`HelmholtzP2mInputs::source_kind`],
//! [`HelmholtzP2lInputs::source_kind`]; CONVENTIONS §3.15, "Dipole sources") P2M and P2L add
//! `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` (and their `_yukawa` forms),
//!
//! ```text
//! P2M   M̂ₙᵐ += Σⱼ e^{Im(k̂)ρⱼ − β} dⱼ · ∇̂(ĵₙ(k̂ρ) Yₙᵐ(ρ̂))(ρⱼ)
//! P2L   L̂ₙᵐ += 4π ik̂ Σⱼ e^{β − Im(k̂)ρⱼ} dⱼ r̂ · ∇̂(ĥₙ(k̂ρ) Yₙᵐ(ρ̂))(ρⱼ)
//! ```
//!
//! with ∇̂(fₙ Yₙᵐ) = k̂ fₙ′ Yₙᵐ ρ̂ + tₙ (∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂), tₙ = fₙ/ρ (P2M's limit
//! k̂/(3s) for n = 1 at ρ = 0). The source store is `tetraleaf-exec`'s densities': after a leaf's
//! triples its w charges per point (with charges), then per point its 3w moment values, component a
//! of column c at 3w j + w a + c (one vector on the complex path, Re d and Im d for complex
//! moments; Yukawa's columns each their own real moment), the moments in the leaf's units (P2L
//! takes d r̂(t|s), exact). The kernels take comptime flags for charges and dipoles, the charge
//! pass's operations unchanged: per entry its charges' tiles, then its moments' tiles, so a call
//! with both is the charges' launch and then the moments' launch, entry by entry (the host's
//! order). The moments' pass projects the moment on ρ̂, θ̂ and φ̂ once per point and stages per
//! degree Aₙ = (W k̂ d_r) fₙ′ and tₙ, and per point W d_θ and W d_φ (W the point's e, or 4π ik̂ e),
//! with the diagonal and the phases; the owner of order m forms Bₙ = (W d_θ) tₙ and
//! Cₙ = (W d_φ) tₙ, runs the column Q̄ₙᵐ with L2P's derivative columns Uₙᵐ and ∂θ Q̄ₙᵐ (order 0 with
//! order 1's column) and adds
//! Aₙ Q̄ₙᵐ cos mφ + Bₙ ∂θQ̄ₙᵐ cos mφ − Cₙ m Uₙᵐ sin mφ into (n, m) and
//! Aₙ Q̄ₙᵐ sin mφ + Bₙ ∂θQ̄ₙᵐ sin mφ + Cₙ m Uₙᵐ cos mφ into (n, −m). A staged point then holds
//! 7 cap + 5 values, not 5 cap + 1 ([`default_layout_for`] fits the tile; 28.7 kB at capacity 512,
//! within CI's 32 kB cube). The projections are not
//! the reference's order (its Cartesian gradient per slot, then the dot product); the contract is
//! docs/helmholtz/tasks/CH7.3c.md's.
//!
//! # Layout and order
//!
//! [`LeafLayout::Cube`], f32 and f64
//! (f32 since Helmholtz CH7.7). The cubes along z are the vectors (or Yukawa's columns), each the
//! one-vector kernel on its own, so vector v of a launch is the one-vector launch on vector v bit
//! for bit.
//!
//! - **P2M**: one cube of U units per box. The points come in tiles of P: each of the first P
//!   units stages one point's weights wₙ = (q e) ĵₙ (n ≤ p), its diagonals Q̄ₘᵐ, cos mφ, sin mφ and
//!   cos θ in shared memory; after `sync_cube` unit u owns the orders m ≡ u (mod U) and, for the
//!   tile's points in point order, runs its column Q̄ₙᵐ (n = m … p) and adds wₙ Q̄ₙᵐ cos mφ (and
//!   sin mφ for −m) into its slots. Coefficient owners, no atomics: a box's multipole depends on
//!   its points in their order alone, at every U and P.
//! - **L2P**: one cube of U units per target leaf, unit u owning the targets u, u + U, …; per
//!   target the radial functions, the per-degree sums of the orders (`LeafL2p`'s step 2), the
//!   degree loop (its step 3) and the gradient in Cartesian components from the harmonics' own
//!   directions. No unit reads another's target, so a target's outputs depend on its offset and
//!   the local alone.
//!
//! The degree is a run-time scalar. The per-unit arrays (radial values and derivatives, L2P's
//! per-degree sums) are local arrays of a comptime capacity, the smallest of [`CAPACITIES`] above
//! p + 2, so a launch compiles one variant per capacity (and path), not one per degree; P2M's
//! tile holds P (5 capacity + 1) values in shared memory. Degrees above
//! [`HELMHOLTZ_LEAF_MAX_DEGREE`] are refused.

use cubecl::prelude::*;

use crate::Precision;
use crate::buffer::{DeviceFloat, DeviceSlice, DeviceSliceMut};
use crate::device::{Device, DeviceInfo};
use crate::error::KernelError;
use crate::leaf::LeafLayout;
use crate::p2p::cube_grid;
use crate::sources::SourceKind;
use crate::view::{BoxCoordinates, IndexView, LeafCoordinates, PointOffsets};

/// The comptime capacities of the per-unit arrays: a launch at degree p takes the smallest
/// above p + 2 (Miller's ratios need p + 2 values).
pub const CAPACITIES: [usize; 5] = [32, 64, 128, 256, 512];

/// The largest degree the kernels take: the largest capacity less the two of Miller's ratios.
pub const HELMHOLTZ_LEAF_MAX_DEGREE: usize = 510;

/// Units per cube of the default layout on CUDA (the target leaves' and boxes' cube, as the
/// Helmholtz P2P's).
pub const CUDA_HELMHOLTZ_LEAF_UNITS: u32 = 32;

/// The most points per P2M tile.
pub const HELMHOLTZ_LEAF_TILE: u32 = 8;

/// The under-range threshold τ = 2⁻⁹⁰⁰ of `tetraleaf_math::orthonormal::leaf` in f64.
const TAU: f64 = f64::from_bits((1023 - 900) << 52);

/// The directions' rescale 2⁶⁰⁰ of `tetraleaf_math::orthonormal::leaf` in f64.
const BIG: f64 = f64::from_bits((1023 + 600) << 52);

/// Miller's growth (`tetraleaf_math::radial`).
const GROWTH: f64 = 1e20;

/// The leaf kernels' thresholds in the working precision (Helmholtz CH7.7), in f64, rounded once
/// to it at the launch: τ and the directions' rescale of `tetraleaf_math::orthonormal::leaf`
/// ([`TAU`] and [`BIG`] in f64, 2⁻¹⁰⁰ and 2¹⁰⁰ in f32, as its `under_range` and `rescale`), and the
/// type's smallest normal value and machine epsilon.
struct Thresholds {
    tau: f64,
    big: f64,
    min: f64,
    eps: f64,
}

impl Thresholds {
    fn of<T: DeviceFloat>() -> Self {
        match T::FLOAT {
            Precision::F64 => Self {
                tau: TAU,
                big: BIG,
                min: f64::MIN_POSITIVE,
                eps: f64::EPSILON,
            },
            Precision::F32 => Self {
                tau: 2f64.powi(-100),
                big: 2f64.powi(100),
                min: f64::from(f32::MIN_POSITIVE),
                eps: f64::from(f32::EPSILON),
            },
        }
    }
}

/// The comptime capacity of degree p.
fn capacity(p: usize) -> usize {
    CAPACITIES
        .into_iter()
        .find(|&c| p + 2 <= c)
        .expect("the degree checked against HELMHOLTZ_LEAF_MAX_DEGREE")
}

/// The path of a Helmholtz leaf call, its wavenumber and its columns (module documentation,
/// "Storage").
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HelmholtzLeafKind {
    /// The complex path: k̂ = `k[0]` + i `k[1]` (Re k̂ ≥ 0, Im k̂ ≥ 0, finite), m `vectors` of
    /// `charges` real columns each (1 or 2), each multipole of `multipole_planes` planes (1 for
    /// real k with real charges, else 2), each local of 2.
    Complex {
        /// k̂ = (Re, Im) in the level's units, rounded to T at the launch.
        k: [f64; 2],
        /// The real columns of one vector's charges: 1 or 2.
        charges: usize,
        /// The charge vectors m, at least 1.
        vectors: usize,
        /// The planes of a multipole: 1 or 2 (P2M; L2P's locals have 2).
        multipole_planes: usize,
    },
    /// Yukawa's real path: κ̂ = `kappa` (≥ 0, finite), `columns` real charge columns, one real
    /// plane per column.
    Yukawa {
        /// κ̂ = Im k̂ in the level's units, rounded to T at the launch.
        kappa: f64,
        /// The real charge columns w, at least 1.
        columns: usize,
    },
}

impl HelmholtzLeafKind {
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

    /// The planes of one vector's multipole: 1 or 2, or 1 per Yukawa column.
    pub fn multipole_planes(self) -> usize {
        match self {
            Self::Complex {
                multipole_planes, ..
            } => multipole_planes,
            Self::Yukawa { .. } => 1,
        }
    }

    /// The planes of one vector's local: 2, or 1 per Yukawa column.
    pub fn local_planes(self) -> usize {
        match self {
            Self::Complex { .. } => 2,
            Self::Yukawa { .. } => 1,
        }
    }

    /// The cubes along z: the vectors m, or the columns w.
    fn launches(self) -> usize {
        match self {
            Self::Complex { vectors, .. } => vectors,
            Self::Yukawa { columns, .. } => columns,
        }
    }

    /// k̂ as (Re, Im), Yukawa's as (0, κ̂).
    fn k(self) -> [f64; 2] {
        match self {
            Self::Complex { k, .. } => k,
            Self::Yukawa { kappa, .. } => [0.0, kappa],
        }
    }

    /// Checks the columns and the wavenumber; with `multipoles` (P2M) also the multipole planes.
    fn check(self, what: &str, multipoles: bool) {
        match self {
            Self::Complex {
                charges,
                vectors,
                multipole_planes,
                ..
            } => {
                assert!(vectors > 0, "{what}: at least one charge vector");
                assert!(
                    charges == 1 || charges == 2,
                    "{what}: 1 or 2 charge columns per vector, got {charges}"
                );
                assert!(
                    !multipoles || multipole_planes == 2 || (multipole_planes == 1 && charges == 1),
                    "{what}: {multipole_planes} multipole planes for {charges} charge columns"
                );
            }
            Self::Yukawa { columns, .. } => {
                assert!(columns > 0, "{what}: at least one charge column");
            }
        }
        let [re, im] = self.k();
        assert!(
            re.is_finite() && im.is_finite() && re >= 0.0 && im >= 0.0,
            "{what}: k̂ = {re} + {im}i outside Re k ≥ 0, Im k ≥ 0"
        );
        if let Self::Complex {
            multipole_planes: 1,
            ..
        } = self
            && multipoles
        {
            assert!(
                im == 0.0,
                "{what}: a one-plane multipole needs real k, got Im k̂ = {im}"
            );
        }
    }
}

/// The level of a call: the power scale s and the damping exponent β of the stored form
/// (`tetraleaf_ref::helmholtz::Level::{scale, damping}`), in the level's units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HelmholtzLeafLevel {
    /// The power scale s, in (0, 1].
    pub scale: f64,
    /// The damping exponent β, at least 0.
    pub damping: f64,
}

/// The inputs of one level's Helmholtz P2M call ([`helmholtz_p2m`]).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzP2mInputs<'a, T: DeviceFloat> {
    /// Row t, box t of the level: the leaves whose points it takes (its own leaf, if any).
    pub view: &'a IndexView,
    /// The point offsets of the source store, by leaf.
    pub source_offsets: &'a PointOffsets,
    /// The source store: per leaf of n points, n leaf-scaled triples, then per point its w =
    /// [`HelmholtzLeafKind::charge_columns`] real charges (with charges), then per point its 3w
    /// moment values (with dipoles; module documentation, "Dipoles").
    pub sources: DeviceSlice<'a, T>,
    /// The strengths of the source store (Helmholtz CH7.3c): charges, dipoles or both.
    pub source_kind: SourceKind,
    /// The path, its wavenumber and its columns.
    pub kind: HelmholtzLeafKind,
    /// The level's scale and damping.
    pub level: HelmholtzLeafLevel,
    /// The degree p of the call.
    pub degree: usize,
    /// The degree q ≥ p of the stored planes: (q + 1)² coefficients each.
    pub stride_degree: usize,
}

/// The inputs of one level's Helmholtz L2P call ([`helmholtz_l2p`]).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzL2pInputs<'a, T: DeviceFloat> {
    /// Row r, the target leaf `first_leaf + r`: the boxes whose locals it evaluates (its own
    /// box), as box indices of the level.
    pub view: &'a IndexView,
    /// The leaf of row 0; rows are consecutive leaves.
    pub first_leaf: usize,
    /// The box of the locals' first block: box b's block at (b − `first_box`) times the block.
    pub first_box: usize,
    /// The point offsets of the target input and output, by leaf.
    pub target_offsets: &'a PointOffsets,
    /// The target input: per leaf of n points, n leaf-scaled triples.
    pub target_input: DeviceSlice<'a, T>,
    /// The path, its wavenumber and its columns.
    pub kind: HelmholtzLeafKind,
    /// The level's scale and damping.
    pub level: HelmholtzLeafLevel,
    /// The degree p of the call.
    pub degree: usize,
    /// The degree q ≥ p of the stored planes: (q + 1)² coefficients each.
    pub stride_degree: usize,
}

/// The charge layout at degree p on CUDA and Metal. The device limits the cube to at most
/// [`CUDA_HELMHOLTZ_LEAF_UNITS`] units. The tile fits up to [`HELMHOLTZ_LEAF_TILE`] points,
/// one per unit, budgeting shared memory at f64 width for both precisions. Equivalent to
/// [`default_layout_for`] with [`SourceKind::Charges`].
///
/// # Panics
///
/// If p exceeds [`HELMHOLTZ_LEAF_MAX_DEGREE`].
pub fn default_layout(info: &DeviceInfo, p: usize) -> LeafLayout {
    default_layout_for(info, p, SourceKind::Charges)
}

/// The default layout on `info` at degree p for the sources `source_kind` (Helmholtz CH7.3c):
/// as [`default_layout`], the tile fitted to the shared memory P2M and P2L stage per point,
/// which dipoles enlarge (module documentation, "Dipoles"). L2P and M2P read no tile.
///
/// # Panics
///
/// If p exceeds [`HELMHOLTZ_LEAF_MAX_DEGREE`].
pub fn default_layout_for(info: &DeviceInfo, p: usize, source_kind: SourceKind) -> LeafLayout {
    assert!(
        p <= HELMHOLTZ_LEAF_MAX_DEGREE,
        "degree {p} above {HELMHOLTZ_LEAF_MAX_DEGREE}"
    );
    let units = CUDA_HELMHOLTZ_LEAF_UNITS.min(info.max_units_per_cube.max(1));
    let per_point = tile_values(capacity(p), source_kind.has_dipoles()) * size_of::<f64>();
    let fit = (info.max_shared_memory / per_point).max(1) as u32;
    LeafLayout::Cube {
        units,
        tile: HELMHOLTZ_LEAF_TILE.min(units).min(fit),
    }
}

/// The shared-memory values per staged point of P2M and P2L at capacity `cap`: the weights, the
/// diagonal, the phases and cos θ, and with `dipoles` the dipole terms' tₙ (complex) and the
/// point's W d_θ and W d_φ (complex).
fn tile_values(cap: usize, dipoles: bool) -> usize {
    if dipoles { 7 * cap + 5 } else { 5 * cap + 1 }
}

/// Checks the layout for P2M and P2L (`tile` staged points, `dipoles` their staged size) or L2P
/// and M2P on `device` at degree p.
fn check_layout(
    info: &DeviceInfo,
    layout: LeafLayout,
    p: usize,
    staged: bool,
    dipoles: bool,
) -> Result<(u32, u32), KernelError> {
    let refuse = |reason: String| KernelError::UnsupportedLayout {
        layout: format!("{layout:?}"),
        reason,
    };
    let LeafLayout::Cube { units, tile } = layout;
    if p > HELMHOLTZ_LEAF_MAX_DEGREE {
        return Err(refuse(format!(
            "degree {p} above {HELMHOLTZ_LEAF_MAX_DEGREE}"
        )));
    }
    if units == 0 || units > info.max_units_per_cube {
        return Err(refuse(format!(
            "{units} units per cube, the device allows 1 to {}",
            info.max_units_per_cube
        )));
    }
    if staged {
        if tile == 0 || tile > units {
            return Err(refuse(format!("a tile of {tile} points for {units} units")));
        }
        let shared = tile as usize * tile_values(capacity(p), dipoles) * size_of::<f64>();
        if shared > info.max_shared_memory {
            return Err(refuse(format!(
                "{shared} B of shared memory for the tile, the device has {}",
                info.max_shared_memory
            )));
        }
    }
    Ok((units, tile))
}

// --- Routines --------------------------------------------------------------------------

/// The real part of a / b by Smith's division (`tetraleaf_math::radial`'s `div`): both
/// branches formed, the one of the larger part of b selected.
#[cube]
fn div_re<F: Float>(ar: F, ai: F, br: F, bi: F) -> F {
    let r1 = bi / br;
    let d1 = br + bi * r1;
    let r2 = br / bi;
    let d2 = br * r2 + bi;
    select(
        F::abs(br) >= F::abs(bi),
        (ar + ai * r1) / d1,
        (ar * r2 + ai) / d2,
    )
}

/// The imaginary part of a / b by Smith's division.
#[cube]
fn div_im<F: Float>(ar: F, ai: F, br: F, bi: F) -> F {
    let r1 = bi / br;
    let d1 = br + bi * r1;
    let r2 = br / bi;
    let d2 = br * r2 + bi;
    select(
        F::abs(br) >= F::abs(bi),
        (ai - ar * r1) / d1,
        (ai * r2 - ar) / d2,
    )
}

/// ĵₙ(z) for n < `len` into (`vr`, `vi`), and with `derivatives` ĵ′ₙ into (`dr`, `di`):
/// `tetraleaf_math::radial::bessel_j`'s operations (module documentation, "Routines"). `eps`
/// is the working precision's epsilon and `growth` is Miller's 10²⁰.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn bessel_j<F: Float>(
    zr: F,
    zi: F,
    s: F,
    len: usize,
    vr: &mut Array<F>,
    vi: &mut Array<F>,
    dr: &mut Array<F>,
    di: &mut Array<F>,
    eps: F,
    growth: F,
    #[comptime] derivatives: bool,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let half = F::new(0.5f32);
    let at_zero = zr == zero && zi == zero;
    // The start order: the forward recursion from `len` until it has grown by 10²⁰.
    let mut start = len + 2;
    if !at_zero {
        let mut gr = zero;
        let mut gi = zero;
        let mut fr = one;
        let mut fi = zero;
        let mut n = len;
        while F::sqrt(fr * fr + fi * fi) < growth {
            let c = F::cast_from(2 * n + 1);
            let ar = fr * c;
            let ai = fi * c;
            let nr = div_re::<F>(ar, ai, zr, zi) - gr;
            let ni = div_im::<F>(ar, ai, zr, zi) - gi;
            gr = fr;
            gi = fi;
            fr = nr;
            fi = ni;
            n += 1;
        }
        start = n;
        if start < len + 2 {
            start = len + 2;
        }
    }
    // The ratios rₙ = jₙ/jₙ₋₁ by the backward recursion rₙ = z/((2n + 1) − z rₙ₊₁).
    let mut rr = zero;
    let mut ri = zero;
    let mut tr = zero;
    let mut ti = zero;
    let mut n = start;
    while n >= 1 {
        let c = F::cast_from(2 * n + 1);
        let mut d_r = c - (zr * rr - zi * ri);
        let mut d_i = zero - (zr * ri + zi * rr);
        if d_r == zero && d_i == zero {
            d_r = eps * c;
            d_i = zero;
        }
        let nr = div_re::<F>(zr, zi, d_r, d_i);
        let ni = div_im::<F>(zr, zi, d_r, d_i);
        rr = nr;
        ri = ni;
        if n == len {
            tr = rr;
            ti = ri;
        } else if n < len {
            vr[n - 1] = rr;
            vi[n - 1] = ri;
        }
        n -= 1;
    }
    // ĵ₀ and ĵ₁: the power series below |z| = 0.5, the closed forms above.
    let mut j0r = one;
    let mut j0i = zero;
    let mut j1r = zero;
    let mut j1i = zero;
    if !at_zero {
        let damp = F::exp(zero - zi);
        if F::sqrt(zr * zr + zi * zi) < half {
            let wr = (zr * zr - zi * zi) * (zero - half);
            let wi = (zr * zi + zi * zr) * (zero - half);
            let mut s0r = zero;
            let mut s0i = zero;
            let mut s1r = zero;
            let mut s1i = zero;
            let mut termr = one;
            let mut termi = zero;
            let mut d0 = one;
            let mut d1 = F::new(3.0f32);
            for k in 0..20usize {
                s0r += termr / d0;
                s0i += termi / d0;
                s1r += termr / d1;
                s1i += termi / d1;
                let nr = (termr * wr - termi * wi) / F::cast_from(k + 1);
                let ni = (termr * wi + termi * wr) / F::cast_from(k + 1);
                termr = nr;
                termi = ni;
                d0 *= F::cast_from(2 * k + 3);
                d1 *= F::cast_from(2 * k + 5);
            }
            j0r = s0r * damp;
            j0i = s0i * damp;
            j1r = (zr * s1r - zi * s1i) * damp;
            j1i = (zr * s1i + zi * s1r) * damp;
        } else {
            let e2 = F::exp(zero - (zi + zi));
            let pr = F::cos(zr) * e2;
            let pi = F::sin(zr) * e2;
            let mr = F::cos(zr);
            let mi = zero - F::sin(zr);
            // sin z = (plus − minus) / 2i, cos z = (plus + minus) / 2.
            let sr = (pi - mi) * half;
            let si = zero - (pr - mr) * half;
            let cr = (pr + mr) * half;
            let ci = (pi + mi) * half;
            j0r = div_re::<F>(sr, si, zr, zi);
            j0i = div_im::<F>(sr, si, zr, zi);
            let ar = div_re::<F>(j0r, j0i, zr, zi);
            let ai = div_im::<F>(j0r, j0i, zr, zi);
            j1r = ar - div_re::<F>(cr, ci, zr, zi);
            j1i = ai - div_im::<F>(cr, ci, zr, zi);
        }
    }
    let use_j1 = j1r * j1r + j1i * j1i > j0r * j0r + j0i * j0i;
    let mut pr = j0r;
    let mut pi = j0i;
    for n in 1..len {
        let rnr = vr[n - 1];
        let rni = vi[n - 1];
        vr[n - 1] = pr;
        vi[n - 1] = pi;
        if n == 1 && use_j1 {
            pr = j1r / s;
            pi = j1i / s;
        } else {
            let ar = pr * rnr - pi * rni;
            let ai = pr * rni + pi * rnr;
            pr = ar / s;
            pi = ai / s;
        }
    }
    vr[len - 1] = pr;
    vi[len - 1] = pi;
    if comptime!(derivatives) {
        let mut xr = (pr * tr - pi * ti) / s;
        let mut xi = (pr * ti + pi * tr) / s;
        if len == 1 && use_j1 {
            xr = j1r / s;
            xi = j1i / s;
        }
        for n in 0..len {
            let mut ur = xr;
            let mut ui = xi;
            if n + 1 < len {
                ur = vr[n + 1];
                ui = vi[n + 1];
            }
            if n == 0 {
                dr[0] = zero - ur * s;
                di[0] = zero - ui * s;
            } else {
                let a = F::cast_from(n) / s;
                let b = F::cast_from(n + 1) * s;
                let c = F::cast_from(2 * n + 1);
                dr[n] = (vr[n - 1] * a - ur * b) / c;
                di[n] = (vi[n - 1] * a - ui * b) / c;
            }
        }
    }
}

/// îₙ(x) for n < `len` into `v`, and with `derivatives` î′ₙ into `d`:
/// `tetraleaf_math::radial::modified_i`'s operations (module documentation, "Routines").
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn modified_i<F: Float>(
    x: F,
    s: F,
    len: usize,
    v: &mut Array<F>,
    d: &mut Array<F>,
    growth: F,
    #[comptime] derivatives: bool,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let two = F::new(2.0f32);
    let mut start = len + 2;
    if x != zero {
        let mut g = zero;
        let mut f = one;
        let mut n = len;
        while F::abs(f) < growth {
            let next = g - f * F::cast_from(2 * n + 1) / x;
            g = f;
            f = next;
            n += 1;
        }
        start = n;
        if start < len + 2 {
            start = len + 2;
        }
    }
    let mut r = zero;
    let mut top = zero;
    let mut n = start;
    while n >= 1 {
        r = x / (F::cast_from(2 * n + 1) + x * r);
        if n == len {
            top = r;
        } else if n < len {
            v[n - 1] = r;
        }
        n -= 1;
    }
    let mut prev = one;
    if x != zero {
        if x < F::new(0.5f32) {
            let w = x * x;
            let mut sum = zero;
            let mut term = one;
            for k in 0..20usize {
                sum += term;
                term = term * w / F::cast_from((2 * k + 2) * (2 * k + 3));
            }
            prev = sum * F::exp(zero - x);
        } else {
            prev = (one - F::exp(zero - two * x)) / (two * x);
        }
    }
    for n in 1..len {
        let rn = v[n - 1];
        v[n - 1] = prev;
        prev = prev * rn / s;
    }
    v[len - 1] = prev;
    if comptime!(derivatives) {
        let next = prev * top / s;
        for n in 0..len {
            let mut up = next;
            if n + 1 < len {
                up = v[n + 1];
            }
            if n == 0 {
                d[0] = up * s;
            } else {
                d[n] = (v[n - 1] * (F::cast_from(n) / s) + up * (F::cast_from(n + 1) * s))
                    / F::cast_from(2 * n + 1);
            }
        }
    }
}

/// dₘ of the harmonics' diagonal: √3 for m = 1, √((2m + 1)/(2m)) above.
#[cube]
fn diagonal_factor<F: Float>(m: usize) -> F {
    let mut d = F::sqrt(F::new(3.0f32));
    if m > 1 {
        d = F::sqrt(F::cast_from(2 * m + 1) / F::cast_from(2 * m));
    }
    d
}

/// aₙₘ = √((4n² − 1)/(n² − m²)) of the recurrence (n ≥ m + 2).
#[cube]
fn step_a<F: Float>(n: usize, m: usize) -> F {
    let nf = F::cast_from(n);
    let mf = F::cast_from(m);
    let nm = nf * nf - mf * mf;
    F::sqrt((F::new(4.0f32) * nf * nf - F::new(1.0f32)) / nm)
}

/// bₙₘ = √((2n + 1)((n − 1)² − m²)/((2n − 3)(n² − m²))) of the recurrence (n ≥ m + 2).
#[cube]
fn step_b<F: Float>(n: usize, m: usize) -> F {
    let nf = F::cast_from(n);
    let mf = F::cast_from(m);
    let one = F::new(1.0f32);
    let two = F::new(2.0f32);
    let nm = nf * nf - mf * mf;
    F::sqrt(
        (two * nf + one) * ((nf - one) * (nf - one) - mf * mf) / ((two * nf - F::new(3.0f32)) * nm),
    )
}

/// cₙₘ = √((2n + 1)(n² − m²)/(2n − 1)) of ∂θ (m ≥ 1, n ≥ m + 1).
#[cube]
fn over_sin_c<F: Float>(n: usize, m: usize) -> F {
    let nf = F::cast_from(n);
    let mf = F::cast_from(m);
    let one = F::new(1.0f32);
    let two = F::new(2.0f32);
    F::sqrt((two * nf + one) * (nf * nf - mf * mf) / (two * nf - one))
}

/// The directions of (x, y, z) into `dir` = (cos θ, sin θ, cos φ, sin φ): `LeafDirections::of`'s
/// operations (the 2⁶⁰⁰ scale where ρ² or r² is below the normal range).
#[cube]
fn directions<F: Float>(x: F, y: F, z: F, dir: &mut Array<F>, big: F, min: F) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let rho2 = x * x + y * y;
    let r2 = rho2 + z * z;
    let s_phi = select(rho2 < min, big, one);
    let xs = x * s_phi;
    let ys = y * s_phi;
    let rho_s = F::sqrt(xs * xs + ys * ys);
    let s_theta = select(r2 < min, big, one);
    let xt = x * s_theta;
    let yt = y * s_theta;
    let zt = z * s_theta;
    let r = F::sqrt(xt * xt + yt * yt + zt * zt);
    let rho = select(s_phi == s_theta, rho_s, rho_s * (one / big));
    let r_safe = select(r > zero, r, one);
    let rho_safe = select(rho_s > zero, rho_s, one);
    dir[0] = select(r > zero, zt / r_safe, one);
    dir[1] = select(r > zero, rho / r_safe, zero);
    dir[2] = select(rho_s > zero, xs / rho_safe, one);
    dir[3] = select(rho_s > zero, ys / rho_safe, zero);
}

// --- The dipole terms (Helmholtz CH7.3c) -------------------------------------------------

/// Stages one point's harmonic diagonal Q̄ₘᵐ, cos mφ and sin mφ (m ≤ p) at `at` and its cos θ
/// at `slot`, from its directions `dir`: the charge passes' staging, restated for the dipole
/// passes.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn stage_angles<F: Float>(
    dir: &Array<F>,
    p: usize,
    at: usize,
    slot: usize,
    y00: F,
    tau: F,
    dg: &mut Shared<[F]>,
    cm: &mut Shared<[F]>,
    sm: &mut Shared<[F]>,
    ct: &mut Shared<[F]>,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let st = dir[1];
    let cp = dir[2];
    let sp = dir[3];
    let mut diag = y00;
    let mut cos_m = one;
    let mut sin_m = zero;
    dg[at] = diag;
    cm[at] = cos_m;
    sm[at] = sin_m;
    for m in 1..p + 1 {
        let next = diagonal_factor::<F>(m) * st * diag;
        diag = select(F::abs(next) < tau, zero, next);
        let c = cos_m;
        let sn = sin_m;
        cos_m = c * cp - sn * sp;
        sin_m = sn * cp + c * sp;
        dg[at + m] = diag;
        cm[at + m] = cos_m;
        sm[at + m] = sin_m;
    }
    ct[slot] = dir[0];
}

/// Stages one dipole's weights at `at` (per degree) and `slot` (per point) (module documentation,
/// "Dipoles"): with the point's weight W = (`wr`, `wi`), W k̂ = (`wkr`, `wki`), the moment d (`d`:
/// the x, y and z components as (re, im) pairs) projected once on ρ̂, θ̂ and φ̂ of `dir`, and the
/// radial values fₙ and derivatives fₙ′ (`fr`, `fi`, `dfr`, `dfi`): Aₙ = (W k̂ d_r) fₙ′ and tₙ = fₙ/ρ
/// (at ρ = 0 `centre` for n = 1 and zero otherwise) for n ≤ p, and the point's W d_θ and W d_φ at
/// 4 `slot` in `pq`, of which the owners form Bₙ = (W d_θ) tₙ and Cₙ = (W d_φ) tₙ. On Yukawa's
/// path everything is real (the imaginary parts are neither read nor written).
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn stage_dipole<F: Float>(
    fr: &Array<F>,
    fi: &Array<F>,
    dfr: &Array<F>,
    dfi: &Array<F>,
    p: usize,
    at: usize,
    dir: &Array<F>,
    r: F,
    d: &Array<F>,
    wr: F,
    wi: F,
    wkr: F,
    wki: F,
    centre_r: F,
    centre_i: F,
    slot: usize,
    a_re: &mut Shared<[F]>,
    a_im: &mut Shared<[F]>,
    t_re: &mut Shared<[F]>,
    t_im: &mut Shared<[F]>,
    pq: &mut Shared<[F]>,
    #[comptime] yukawa: bool,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let ct = dir[0];
    let st = dir[1];
    let cp = dir[2];
    let sp = dir[3];
    // ρ̂ = (st cp, st sp, ct), θ̂ = (ct cp, ct sp, −st), φ̂ = (−sp, cp, 0).
    let rx = st * cp;
    let ry = st * sp;
    let tx = ct * cp;
    let ty = ct * sp;
    let dr_r = d[0] * rx + d[2] * ry + d[4] * ct;
    let dt_r = d[0] * tx + d[2] * ty - d[4] * st;
    let dp_r = d[2] * cp - d[0] * sp;
    let inv_r = select(r > zero, one / select(r > zero, r, one), zero);
    if yukawa {
        let pa = wkr * dr_r;
        pq[4 * slot] = wr * dt_r;
        pq[4 * slot + 2] = wr * dp_r;
        for n in 0..p + 1 {
            let mut t = zero;
            if r > zero {
                t = fr[n] * inv_r;
            } else if n == 1 {
                t = centre_r;
            }
            a_re[at + n] = pa * dfr[n];
            t_re[at + n] = t;
        }
    } else {
        let dr_i = d[1] * rx + d[3] * ry + d[5] * ct;
        let dt_i = d[1] * tx + d[3] * ty - d[5] * st;
        let dp_i = d[3] * cp - d[1] * sp;
        let par = wkr * dr_r - wki * dr_i;
        let pai = wkr * dr_i + wki * dr_r;
        pq[4 * slot] = wr * dt_r - wi * dt_i;
        pq[4 * slot + 1] = wr * dt_i + wi * dt_r;
        pq[4 * slot + 2] = wr * dp_r - wi * dp_i;
        pq[4 * slot + 3] = wr * dp_i + wi * dp_r;
        for n in 0..p + 1 {
            let mut tr = zero;
            let mut ti = zero;
            if r > zero {
                tr = fr[n] * inv_r;
                ti = fi[n] * inv_r;
            } else if n == 1 {
                tr = centre_r;
                ti = centre_i;
            }
            let gr = dfr[n];
            let gi = dfi[n];
            a_re[at + n] = par * gr - pai * gi;
            a_im[at + n] = par * gi + pai * gr;
            t_re[at + n] = tr;
            t_im[at + n] = ti;
        }
    }
}

/// The owner's dipole terms of one staged point (at `at` and `slot`, cos θ `cos_theta`) and one
/// order m: the column Q̄ₙᵐ and the derivative columns Uₙᵐ and ∂θ Q̄ₙᵐ (L2P's; order 0 runs order 1's
/// column alongside for ∂θ Q̄ₙ⁰ = −√(n(n + 1)/2) Q̄ₙ¹), and Bₙ = (W d_θ) tₙ and Cₙ = (W d_φ) tₙ from
/// the staged tₙ, adding Aₙ Q̄ cos mφ + Bₙ ∂θQ̄ cos mφ − Cₙ m U sin mφ into (n, m) and
/// Aₙ Q̄ sin mφ + Bₙ ∂θQ̄ sin mφ + Cₙ m U cos mφ into (n, −m) of the expansion at `first`, its
/// imaginary plane `stride` on when `two_planes` (complex: `two_planes` or the complex path's one
/// plane of a real multipole, `yukawa` the real path).
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn add_dipole_order<F: Float>(
    out: &mut [F],
    first: usize,
    stride: usize,
    p: usize,
    m: usize,
    at: usize,
    slot: usize,
    cos_theta: F,
    tau: F,
    dg: &Shared<[F]>,
    cm: &Shared<[F]>,
    sm: &Shared<[F]>,
    a_re: &Shared<[F]>,
    a_im: &Shared<[F]>,
    t_re: &Shared<[F]>,
    t_im: &Shared<[F]>,
    pq: &Shared<[F]>,
    #[comptime] two_planes: bool,
    #[comptime] yukawa: bool,
) {
    let zero = F::new(0.0f32);
    let pbr = pq[4 * slot];
    let pcr = pq[4 * slot + 2];
    let mut pbi = zero;
    let mut pci = zero;
    if !yukawa {
        pbi = pq[4 * slot + 1];
        pci = pq[4 * slot + 3];
    }
    if m == 0 {
        // Q̄ₙ⁰ and, for n ≥ 1, Q̄ₙ¹ from the diagonal Q̄₁¹.
        let mut a2 = zero;
        let mut a1 = zero;
        let mut b2 = zero;
        let mut b1 = zero;
        for n in 0..p + 1 {
            let mut q0 = dg[at];
            if n == 1 {
                q0 = F::sqrt(F::new(3.0f32)) * cos_theta * a1;
            } else if n > 1 {
                q0 = step_a::<F>(n, 0usize) * cos_theta * a1 - step_b::<F>(n, 0usize) * a2;
            }
            a2 = a1;
            a1 = q0;
            let mut d0 = zero;
            if n >= 1 {
                let mut q1 = dg[at + 1];
                if n == 2 {
                    q1 = F::sqrt(F::new(5.0f32)) * cos_theta * b1;
                } else if n > 2 {
                    q1 = step_a::<F>(n, 1usize) * cos_theta * b1 - step_b::<F>(n, 1usize) * b2;
                }
                b2 = b1;
                b1 = q1;
                let ladder = F::sqrt(F::cast_from(n * (n + 1)) / F::new(2.0f32));
                d0 = zero - ladder * q1;
            }
            // Bₙ = (W d_θ) tₙ.
            let tr = t_re[at + n];
            let mut br = pbr * tr;
            let mut bi = zero;
            if !yukawa {
                let ti = t_im[at + n];
                br = pbr * tr - pbi * ti;
                bi = pbr * ti + pbi * tr;
            }
            let pos = first + n * n + n;
            out[pos] += a_re[at + n] * q0 + br * d0;
            if two_planes {
                out[pos + stride] += a_im[at + n] * q0 + bi * d0;
            }
        }
    } else {
        let cos_m = cm[at + m];
        let sin_m = sm[at + m];
        let over = diagonal_factor::<F>(m) * dg[at + m - 1];
        let u_start = select(F::abs(over) < tau, zero, over);
        let mf = F::cast_from(m);
        let mut q2 = zero;
        let mut q1 = zero;
        let mut u2 = zero;
        let mut u1 = zero;
        for n in m..p + 1 {
            let mut qn = dg[at + m];
            let mut un = u_start;
            if n == m + 1 {
                let f = F::sqrt(F::cast_from(2 * m + 3));
                qn = f * cos_theta * q1;
                un = f * cos_theta * u1;
            } else if n > m + 1 {
                let a = step_a::<F>(n, m);
                let bb = step_b::<F>(n, m);
                qn = a * cos_theta * q1 - bb * q2;
                un = a * cos_theta * u1 - bb * u2;
            }
            let u_prev = u1;
            q2 = q1;
            q1 = qn;
            u2 = u1;
            u1 = un;
            let mut dth = F::cast_from(n) * cos_theta * un;
            if n > m {
                dth -= over_sin_c::<F>(n, m) * u_prev;
            }
            let wm = mf * un;
            let y_pos = qn * cos_m;
            let y_neg = qn * sin_m;
            let t_pos = dth * cos_m;
            let t_neg = dth * sin_m;
            let w_pos = zero - wm * sin_m;
            let w_neg = wm * cos_m;
            let pos = first + n * n + n + m;
            let neg = first + n * n + n - m;
            // Bₙ = (W d_θ) tₙ and Cₙ = (W d_φ) tₙ.
            let tr = t_re[at + n];
            let mut br = pbr * tr;
            let mut bi = zero;
            let mut cr = pcr * tr;
            let mut ci = zero;
            if !yukawa {
                let ti = t_im[at + n];
                br = pbr * tr - pbi * ti;
                bi = pbr * ti + pbi * tr;
                cr = pcr * tr - pci * ti;
                ci = pcr * ti + pci * tr;
            }
            let ar = a_re[at + n];
            out[pos] += ar * y_pos + br * t_pos + cr * w_pos;
            out[neg] += ar * y_neg + br * t_neg + cr * w_neg;
            if two_planes {
                let ai = a_im[at + n];
                out[pos + stride] += ai * y_pos + bi * t_pos + ci * w_pos;
                out[neg + stride] += ai * y_neg + bi * t_neg + ci * w_neg;
            }
        }
    }
}

// --- P2M ---------------------------------------------------------------------------------

/// P2M in the cube layout (module documentation, "Layout and order"): one cube per box, the
/// cube at z the vector (complex path) or the charge column (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_if,
    reason = "a kernel's arguments are its buffers and scalars, #[cube] code has no iterators, and \
              a comptime condition stays apart from a run-time one"
)]
fn helmholtz_p2m_kernel<F: Float + LaunchArg>(
    row_offsets: &[u32],
    entries: &[u32],
    source_offsets: &[u32],
    sources: &[F],
    out: &mut [F],
    source_base: u32,
    out_base: u32,
    nrows: u32,
    columns: u32,
    degree: u32,
    stride: u32,
    block: u32,
    k_re: F,
    k_im: F,
    scale: F,
    damping: F,
    y00: F,
    tau: F,
    big: F,
    min: F,
    eps: F,
    growth: F,
    #[comptime] units: usize,
    #[comptime] tile: usize,
    #[comptime] cap: usize,
    #[comptime] yukawa: bool,
    #[comptime] complex: bool,
    #[comptime] two_planes: bool,
    #[comptime] charges: bool,
    #[comptime] dipoles: bool,
) {
    let mut w_re = Shared::<[F]>::new_slice(tile * cap);
    let mut w_im = Shared::<[F]>::new_slice(tile * cap);
    let mut dg = Shared::<[F]>::new_slice(tile * cap);
    let mut cm = Shared::<[F]>::new_slice(tile * cap);
    let mut sm = Shared::<[F]>::new_slice(tile * cap);
    let mut ct = Shared::<[F]>::new_slice(tile);
    // The dipole pass's tₙ and per point W d_θ and W d_φ (its Aₙ in w_re and w_im).
    let mut t_re = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * cap } else { 1 }));
    let mut t_im = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * cap } else { 1 }));
    let mut pq = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * 4 } else { 1 }));
    let mut jr = Array::<F>::new(cap);
    let mut ji = Array::<F>::new(cap);
    let mut unused = Array::<F>::new(1usize);
    let mut unused2 = Array::<F>::new(1usize);
    let mut djr = Array::<F>::new(comptime!(if dipoles { cap } else { 1 }));
    let mut dji = Array::<F>::new(comptime!(if dipoles { cap } else { 1 }));
    let mut moment = Array::<F>::new(6usize);
    let mut dir = Array::<F>::new(4usize);
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let s = F::cast_from(scale);
    let beta = F::cast_from(damping);
    let y00 = F::cast_from(y00);
    let tau = F::cast_from(tau);
    let big = F::cast_from(big);
    let min = F::cast_from(min);
    let eps = F::cast_from(eps);
    let growth = F::cast_from(growth);
    let u = UNIT_POS as usize;
    let v = CUBE_POS_Z as usize;
    let row = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let p = degree as usize;
    let w = columns as usize;
    let stride = stride as usize;
    // The cube's charge column (its real part) and its multipole's first value.
    let mut q_col = v;
    let mut first = out_base as usize + row * block as usize + v * stride;
    if !yukawa {
        let mut planes = 1usize;
        if two_planes {
            planes = 2usize;
        }
        first = out_base as usize + row * block as usize + v * planes * stride;
        if complex {
            q_col = 2 * v;
        }
    }
    // The values per point: the triple, the w charges, the 3w moment values (CONVENTIONS §3.13,
    // "Source chunks"; module documentation, "Dipoles").
    let mut charge_values = 0usize;
    if charges {
        charge_values = w;
    }
    let mut point_size = 3 + charge_values;
    if dipoles {
        point_size += 3 * w;
    }
    // The tangential factor's limit at the centre, k̂/(3s) for n = 1.
    let three_s = F::new(3.0f32) * s;
    let centre_r = k_re * (one / three_s);
    let centre_i = k_im * (one / three_s);
    // The row condition is the same for every unit of the cube: every barrier below is
    // reached by all of them or by none.
    if row < nrows as usize {
        for e in row_offsets[row] as usize..row_offsets[row + 1] as usize {
            let leaf = entries[e] as usize;
            let p_first = source_offsets[leaf] as usize;
            let n_s = source_offsets[leaf + 1] as usize - p_first;
            let chunk = source_base as usize + point_size * p_first;
            let mut k0 = 0usize;
            if !charges {
                k0 = n_s;
            }
            while k0 < n_s {
                let mut count = n_s - k0;
                if count > tile {
                    count = tile;
                }
                if u < count {
                    // Stage point k0 + u: its weights, diagonals, phases and cos θ.
                    let j = k0 + u;
                    let x = sources[chunk + 3 * j];
                    let y = sources[chunk + 3 * j + 1];
                    let z = sources[chunk + 3 * j + 2];
                    directions::<F>(x, y, z, &mut dir, big, min);
                    let r = F::sqrt(x * x + y * y + z * z);
                    let qa = sources[chunk + 3 * n_s + j * w + q_col];
                    let mut qb = zero;
                    if complex {
                        qb = sources[chunk + 3 * n_s + j * w + q_col + 1];
                    }
                    let at = u * cap;
                    if yukawa {
                        modified_i::<F>(k_im * r, s, p + 1, &mut jr, &mut unused, growth, false);
                        let qe = qa * F::exp(k_im * r - beta);
                        for n in 0..p + 1 {
                            w_re[at + n] = qe * jr[n];
                            w_im[at + n] = zero;
                        }
                    } else {
                        bessel_j::<F>(
                            k_re * r,
                            k_im * r,
                            s,
                            p + 1,
                            &mut jr,
                            &mut ji,
                            &mut unused,
                            &mut unused2,
                            eps,
                            growth,
                            false,
                        );
                        let ex = F::exp(k_im * r - beta);
                        let qer = qa * ex;
                        let qei = qb * ex;
                        for n in 0..p + 1 {
                            w_re[at + n] = qer * jr[n] - qei * ji[n];
                            w_im[at + n] = qer * ji[n] + qei * jr[n];
                        }
                    }
                    let st = dir[1];
                    let cp = dir[2];
                    let sp = dir[3];
                    let mut diag = y00;
                    let mut cos_m = one;
                    let mut sin_m = zero;
                    dg[at] = diag;
                    cm[at] = cos_m;
                    sm[at] = sin_m;
                    for m in 1..p + 1 {
                        let next = diagonal_factor::<F>(m) * st * diag;
                        diag = select(F::abs(next) < tau, zero, next);
                        let c = cos_m;
                        let sn = sin_m;
                        cos_m = c * cp - sn * sp;
                        sin_m = sn * cp + c * sp;
                        dg[at + m] = diag;
                        cm[at + m] = cos_m;
                        sm[at + m] = sin_m;
                    }
                    ct[u] = dir[0];
                }
                sync_cube();
                // The owner of the orders m ≡ u (mod U): the tile's points in point order.
                let mut m = u;
                while m <= p {
                    for i in 0..count {
                        let at = i * cap;
                        let cos_theta = ct[i];
                        let cos_m = cm[at + m];
                        let sin_m = sm[at + m];
                        let mut two_back = zero;
                        let mut one_back = zero;
                        for n in m..p + 1 {
                            let mut qn = dg[at + m];
                            if n == m + 1 {
                                qn = F::sqrt(F::cast_from(2 * m + 3)) * cos_theta * one_back;
                            } else if n > m + 1 {
                                qn = step_a::<F>(n, m) * cos_theta * one_back
                                    - step_b::<F>(n, m) * two_back;
                            }
                            two_back = one_back;
                            one_back = qn;
                            let wr = w_re[at + n];
                            let wi = w_im[at + n];
                            let pos = first + n * n + n + m;
                            let y_pos = qn * cos_m;
                            out[pos] += wr * y_pos;
                            if two_planes {
                                out[pos + stride] += wi * y_pos;
                            }
                            if m > 0 {
                                let neg = first + n * n + n - m;
                                let y_neg = qn * sin_m;
                                out[neg] += wr * y_neg;
                                if two_planes {
                                    out[neg + stride] += wi * y_neg;
                                }
                            }
                        }
                    }
                    m += units;
                }
                sync_cube();
                k0 += tile;
            }
            // The entry's moments, after its charges.
            if dipoles {
                let moments = chunk + (3 + charge_values) * n_s;
                let mut k0 = 0usize;
                while k0 < n_s {
                    let mut count = n_s - k0;
                    if count > tile {
                        count = tile;
                    }
                    if u < count {
                        let j = k0 + u;
                        let x = sources[chunk + 3 * j];
                        let y = sources[chunk + 3 * j + 1];
                        let z = sources[chunk + 3 * j + 2];
                        directions::<F>(x, y, z, &mut dir, big, min);
                        let r = F::sqrt(x * x + y * y + z * z);
                        let m_at = moments + 3 * w * j + q_col;
                        for a in 0..3usize {
                            moment[2 * a] = sources[m_at + a * w];
                            moment[2 * a + 1] = zero;
                            if complex {
                                moment[2 * a + 1] = sources[m_at + a * w + 1];
                            }
                        }
                        let at = u * cap;
                        let ex = F::exp(k_im * r - beta);
                        if yukawa {
                            modified_i::<F>(k_im * r, s, p + 1, &mut jr, &mut djr, growth, true);
                            stage_dipole::<F>(
                                &jr,
                                &ji,
                                &djr,
                                &dji,
                                p,
                                at,
                                &dir,
                                r,
                                &moment,
                                ex,
                                zero,
                                ex * k_im,
                                zero,
                                centre_i,
                                zero,
                                u,
                                &mut w_re,
                                &mut w_im,
                                &mut t_re,
                                &mut t_im,
                                &mut pq,
                                true,
                            );
                        } else {
                            bessel_j::<F>(
                                k_re * r,
                                k_im * r,
                                s,
                                p + 1,
                                &mut jr,
                                &mut ji,
                                &mut djr,
                                &mut dji,
                                eps,
                                growth,
                                true,
                            );
                            stage_dipole::<F>(
                                &jr,
                                &ji,
                                &djr,
                                &dji,
                                p,
                                at,
                                &dir,
                                r,
                                &moment,
                                ex,
                                zero,
                                ex * k_re,
                                ex * k_im,
                                centre_r,
                                centre_i,
                                u,
                                &mut w_re,
                                &mut w_im,
                                &mut t_re,
                                &mut t_im,
                                &mut pq,
                                false,
                            );
                        }
                        stage_angles::<F>(
                            &dir, p, at, u, y00, tau, &mut dg, &mut cm, &mut sm, &mut ct,
                        );
                    }
                    sync_cube();
                    let mut m = u;
                    while m <= p {
                        for i in 0..count {
                            add_dipole_order::<F>(
                                out,
                                first,
                                stride,
                                p,
                                m,
                                i * cap,
                                i,
                                ct[i],
                                tau,
                                &dg,
                                &cm,
                                &sm,
                                &w_re,
                                &w_im,
                                &t_re,
                                &t_im,
                                &pq,
                                two_planes,
                                yukawa,
                            );
                        }
                        m += units;
                    }
                    sync_cube();
                    k0 += tile;
                }
            }
        }
    }
}

// --- L2P ---------------------------------------------------------------------------------

/// L2P in the cube layout (module documentation, "Layout and order"): one cube per target
/// leaf, the cube at z the vector (complex path) or the column (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_if,
    reason = "a kernel's arguments are its buffers and scalars, #[cube] code has no iterators, and \
              a comptime condition stays apart from a run-time one"
)]
fn helmholtz_l2p_kernel<F: Float + LaunchArg>(
    row_offsets: &[u32],
    entries: &[u32],
    target_offsets: &[u32],
    target_input: &[F],
    locals: &[F],
    out: &mut [F],
    input_base: u32,
    locals_base: u32,
    out_base: u32,
    first_leaf: u32,
    first_box: u32,
    nrows: u32,
    out_columns: u32,
    degree: u32,
    stride: u32,
    block: u32,
    k_re: F,
    k_im: F,
    scale: F,
    damping: F,
    y00: F,
    tau: F,
    big: F,
    min: F,
    eps: F,
    growth: F,
    #[comptime] units: usize,
    #[comptime] cap: usize,
    #[comptime] yukawa: bool,
    #[comptime] gradients: bool,
) {
    let mut jr = Array::<F>::new(cap);
    let mut ji = Array::<F>::new(cap);
    let mut djr = Array::<F>::new(cap);
    let mut dji = Array::<F>::new(cap);
    let mut val_r = Array::<F>::new(cap);
    let mut val_i = Array::<F>::new(cap);
    let mut th_r = Array::<F>::new(cap);
    let mut th_i = Array::<F>::new(cap);
    let mut ph_r = Array::<F>::new(cap);
    let mut ph_i = Array::<F>::new(cap);
    let mut dir = Array::<F>::new(4usize);
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let s = F::cast_from(scale);
    let beta = F::cast_from(damping);
    let y00 = F::cast_from(y00);
    let tau = F::cast_from(tau);
    let big = F::cast_from(big);
    let min = F::cast_from(min);
    let eps = F::cast_from(eps);
    let growth = F::cast_from(growth);
    let u = UNIT_POS as usize;
    let v = CUBE_POS_Z as usize;
    let row = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let p = degree as usize;
    let o = out_columns as usize;
    let stride = stride as usize;
    // The tangential factor's limit at the centre, k̂/(3s) for n = 1.
    let three_s = F::new(3.0f32) * s;
    let centre_r = k_re * (one / three_s);
    let centre_i = k_im * (one / three_s);
    if row < nrows as usize {
        let t_leaf = first_leaf as usize + row;
        let t_first = target_offsets[t_leaf] as usize;
        let n_t = target_offsets[t_leaf + 1] as usize - t_first;
        let mut per_point = o;
        if gradients {
            per_point = 4 * o;
        }
        let chunk = out_base as usize + per_point * t_first;
        let mut out_col = v;
        let mut planes = 1usize;
        if !yukawa {
            out_col = 2 * v;
            planes = 2usize;
        }
        let mut t = u;
        while t < n_t {
            let x = target_input[input_base as usize + 3 * (t_first + t)];
            let y = target_input[input_base as usize + 3 * (t_first + t) + 1];
            let z = target_input[input_base as usize + 3 * (t_first + t) + 2];
            directions::<F>(x, y, z, &mut dir, big, min);
            let cos_theta = dir[0];
            let st = dir[1];
            let cp = dir[2];
            let sp = dir[3];
            let r = F::sqrt(x * x + y * y + z * z);
            let mut phi_r = zero;
            let mut phi_i = zero;
            let mut g0r = zero;
            let mut g0i = zero;
            let mut g1r = zero;
            let mut g1i = zero;
            let mut g2r = zero;
            let mut g2i = zero;
            for e in row_offsets[row] as usize..row_offsets[row + 1] as usize {
                let b = entries[e] as usize;
                // An entry below first_box addresses no block of the locals: skipped.
                let b = select(b >= first_box as usize, b, first_box as usize);
                let skip = (entries[e] as usize) < first_box as usize;
                let base = locals_base as usize
                    + (b - first_box as usize) * block as usize
                    + v * planes * stride;
                let ex = F::exp(k_im * r - beta);
                if yukawa {
                    modified_i::<F>(k_im * r, s, p + 1, &mut jr, &mut djr, growth, gradients);
                } else {
                    bessel_j::<F>(
                        k_re * r,
                        k_im * r,
                        s,
                        p + 1,
                        &mut jr,
                        &mut ji,
                        &mut djr,
                        &mut dji,
                        eps,
                        growth,
                        gradients,
                    );
                }
                for n in 0..p + 1 {
                    val_r[n] = zero;
                    val_i[n] = zero;
                    th_r[n] = zero;
                    th_i[n] = zero;
                    ph_r[n] = zero;
                    ph_i[n] = zero;
                }
                // Order 0 (and with gradients order 1 alongside, for ∂θ Q̄ₙ⁰ = −√(n(n + 1)/2) Q̄ₙ¹).
                let first_diag = diagonal_factor::<F>(1usize) * st * y00;
                let diag1 = select(F::abs(first_diag) < tau, zero, first_diag);
                let mut a2 = zero;
                let mut a1 = zero;
                let mut b2 = zero;
                let mut b1 = zero;
                for n in 0..p + 1 {
                    let mut q0 = y00;
                    if n == 1 {
                        q0 = F::sqrt(F::new(3.0f32)) * cos_theta * a1;
                    } else if n > 1 {
                        q0 = step_a::<F>(n, 0usize) * cos_theta * a1 - step_b::<F>(n, 0usize) * a2;
                    }
                    a2 = a1;
                    a1 = q0;
                    let cr = locals[base + n * n + n];
                    let mut ci = zero;
                    if !yukawa {
                        ci = locals[base + stride + n * n + n];
                    }
                    val_r[n] += q0 * cr;
                    val_i[n] += q0 * ci;
                    if gradients {
                        if n >= 1 {
                            let mut q1 = diag1;
                            if n == 2 {
                                q1 = F::sqrt(F::new(5.0f32)) * cos_theta * b1;
                            } else if n > 2 {
                                q1 = step_a::<F>(n, 1usize) * cos_theta * b1
                                    - step_b::<F>(n, 1usize) * b2;
                            }
                            b2 = b1;
                            b1 = q1;
                            let ladder = F::sqrt(F::cast_from(n * (n + 1)) / F::new(2.0f32));
                            let d0 = zero - ladder * q1;
                            th_r[n] += d0 * cr;
                            th_i[n] += d0 * ci;
                        }
                    }
                }
                // Orders m ≥ 1: the column Q̄ₙᵐ, and with gradients Uₙᵐ and ∂θ Q̄ₙᵐ.
                let mut diag = y00;
                let mut cos_m = one;
                let mut sin_m = zero;
                for m in 1..p + 1 {
                    let dm = diagonal_factor::<F>(m);
                    let over = dm * diag;
                    let u_start = select(F::abs(over) < tau, zero, over);
                    let next = dm * st * diag;
                    diag = select(F::abs(next) < tau, zero, next);
                    let c = cos_m;
                    let sn = sin_m;
                    cos_m = c * cp - sn * sp;
                    sin_m = sn * cp + c * sp;
                    let mf = F::cast_from(m);
                    let mut q2 = zero;
                    let mut q1 = zero;
                    let mut u2 = zero;
                    let mut u1 = zero;
                    for n in m..p + 1 {
                        let mut qn = diag;
                        let mut un = u_start;
                        if n == m + 1 {
                            let f = F::sqrt(F::cast_from(2 * m + 3));
                            qn = f * cos_theta * q1;
                            un = f * cos_theta * u1;
                        } else if n > m + 1 {
                            let a = step_a::<F>(n, m);
                            let bb = step_b::<F>(n, m);
                            qn = a * cos_theta * q1 - bb * q2;
                            un = a * cos_theta * u1 - bb * u2;
                        }
                        let u_prev = u1;
                        q2 = q1;
                        q1 = qn;
                        u2 = u1;
                        u1 = un;
                        let pos = base + n * n + n + m;
                        let neg = base + n * n + n - m;
                        let pr = locals[pos];
                        let nr = locals[neg];
                        let mut pi = zero;
                        let mut ni = zero;
                        if !yukawa {
                            pi = locals[pos + stride];
                            ni = locals[neg + stride];
                        }
                        let ar = pr * cos_m + nr * sin_m;
                        let ai = pi * cos_m + ni * sin_m;
                        val_r[n] += qn * ar;
                        val_i[n] += qn * ai;
                        if gradients {
                            let mut dth = F::cast_from(n) * cos_theta * un;
                            if n > m {
                                dth -= over_sin_c::<F>(n, m) * u_prev;
                            }
                            let br = nr * cos_m - pr * sin_m;
                            let bi = ni * cos_m - pi * sin_m;
                            th_r[n] += dth * ar;
                            th_i[n] += dth * ai;
                            let wm = mf * un;
                            ph_r[n] += wm * br;
                            ph_i[n] += wm * bi;
                        }
                    }
                }
                // The degree loop.
                let mut fr = zero;
                let mut fi = zero;
                let mut rad_r = zero;
                let mut rad_i = zero;
                let mut pol_r = zero;
                let mut pol_i = zero;
                let mut az_r = zero;
                let mut az_i = zero;
                let inv_r = select(r > zero, one / select(r > zero, r, one), zero);
                for n in 0..p + 1 {
                    let vr = val_r[n];
                    let vi = val_i[n];
                    if yukawa {
                        fr += jr[n] * vr;
                    } else {
                        fr += jr[n] * vr - ji[n] * vi;
                        fi += jr[n] * vi + ji[n] * vr;
                    }
                    if gradients {
                        let mut tr = zero;
                        let mut ti = zero;
                        if r > zero {
                            tr = jr[n] * inv_r;
                            if !yukawa {
                                ti = ji[n] * inv_r;
                            }
                        } else if n == 1 {
                            tr = centre_r;
                            if yukawa {
                                tr = centre_i;
                            } else {
                                ti = centre_i;
                            }
                        }
                        let hr = th_r[n];
                        let hi = th_i[n];
                        let wr = ph_r[n];
                        let wi = ph_i[n];
                        if yukawa {
                            rad_r += djr[n] * vr;
                            pol_r += tr * hr;
                            az_r += tr * wr;
                        } else {
                            rad_r += djr[n] * vr - dji[n] * vi;
                            rad_i += djr[n] * vi + dji[n] * vr;
                            pol_r += tr * hr - ti * hi;
                            pol_i += tr * hi + ti * hr;
                            az_r += tr * wr - ti * wi;
                            az_i += tr * wi + ti * wr;
                        }
                    }
                }
                if !skip {
                    phi_r += fr * ex;
                    phi_i += fi * ex;
                }
                if gradients {
                    if !skip {
                        // k̂ times the radial part (κ̂ on Yukawa's path), then the Cartesian frame.
                        let mut kr_r = k_re * rad_r - k_im * rad_i;
                        let mut kr_i = k_re * rad_i + k_im * rad_r;
                        if yukawa {
                            kr_r = k_im * rad_r;
                            kr_i = zero;
                        }
                        let a0 = st * cp;
                        let a1 = cos_theta * cp;
                        let a2 = st * sp;
                        let a3 = cos_theta * sp;
                        g0r += (kr_r * a0 + pol_r * a1 + az_r * (zero - sp)) * ex;
                        g0i += (kr_i * a0 + pol_i * a1 + az_i * (zero - sp)) * ex;
                        g1r += (kr_r * a2 + pol_r * a3 + az_r * cp) * ex;
                        g1i += (kr_i * a2 + pol_i * a3 + az_i * cp) * ex;
                        g2r += (kr_r * cos_theta + pol_r * (zero - st)) * ex;
                        g2i += (kr_i * cos_theta + pol_i * (zero - st)) * ex;
                    }
                }
            }
            let phi_at = chunk + out_col * n_t + t;
            out[phi_at] += phi_r;
            if !yukawa {
                out[phi_at + n_t] += phi_i;
            }
            if gradients {
                let g_at = chunk + o * n_t + 3 * (out_col * n_t + t);
                out[g_at] += g0r;
                out[g_at + 1] += g1r;
                out[g_at + 2] += g2r;
                if !yukawa {
                    let g_im = g_at + 3 * n_t;
                    out[g_im] += g0i;
                    out[g_im + 1] += g1i;
                    out[g_im + 2] += g2i;
                }
            }
            t += units;
        }
    }
}

// --- The singular functions (Helmholtz CH7.3b) ---------------------------------------------

/// ĥₙ(z) for n < `len` into (`vr`, `vi`), and with `derivatives` ĥ′ₙ into (`dr`, `di`):
/// `tetraleaf_math::radial::hankel_h`'s operations (the upward recursion from the closed forms of
/// orders 0 and 1). z ≠ 0.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "the routine's buffers and scalars; #[cube] code has no tuples to return"
)]
fn hankel_h<F: Float>(
    zr: F,
    zi: F,
    s: F,
    len: usize,
    vr: &mut Array<F>,
    vi: &mut Array<F>,
    dr: &mut Array<F>,
    di: &mut Array<F>,
    #[comptime] derivatives: bool,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    // e^{iz} e^{Im z} = e^{i Re z}; h₀ = −i e^{iz}/z, h₁ = −e^{iz}(z + i)/z².
    let er = F::cos(zr);
    let ei = F::sin(zr);
    let h0r = zero - div_re::<F>(zero - ei, er, zr, zi);
    let h0i = zero - div_im::<F>(zero - ei, er, zr, zi);
    let ar = er * zr - ei * (zi + one);
    let ai = er * (zi + one) + ei * zr;
    let br = div_re::<F>(ar, ai, zr, zi);
    let bi = div_im::<F>(ar, ai, zr, zi);
    let h1r = (zero - div_re::<F>(br, bi, zr, zi)) * s;
    let h1i = (zero - div_im::<F>(br, bi, zr, zi)) * s;
    let mut pr = h0r;
    let mut pi = h0i;
    let mut cr = h1r;
    let mut ci = h1i;
    vr[0] = h0r;
    vi[0] = h0i;
    let ss = s * s;
    for n in 1..len {
        vr[n] = cr;
        vi[n] = ci;
        let c = F::cast_from(2 * n + 1) * s;
        let xr = div_re::<F>(cr * c, ci * c, zr, zi) - pr * ss;
        let xi = div_im::<F>(cr * c, ci * c, zr, zi) - pi * ss;
        pr = cr;
        pi = ci;
        cr = xr;
        ci = xi;
    }
    if comptime!(derivatives) {
        let mut ur = h1r;
        let mut ui = h1i;
        if len > 1 {
            ur = vr[1];
            ui = vi[1];
        }
        dr[0] = (zero - ur) / s;
        di[0] = (zero - ui) / s;
        for n in 1..len {
            let c = F::cast_from(n + 1);
            dr[n] = vr[n - 1] * s - div_re::<F>(vr[n] * c, vi[n] * c, zr, zi);
            di[n] = vi[n - 1] * s - div_im::<F>(vr[n] * c, vi[n] * c, zr, zi);
        }
    }
}

/// k̂ₙ(x) for n < `len` into `v`, and with `derivatives` k̂′ₙ into `d`:
/// `tetraleaf_math::radial::modified_k`'s operations. x > 0.
#[cube]
fn modified_k<F: Float>(
    x: F,
    s: F,
    len: usize,
    v: &mut Array<F>,
    d: &mut Array<F>,
    #[comptime] derivatives: bool,
) {
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let k0 = one / x;
    let k1 = (one + x) / x / x * s;
    let mut a = k0;
    let mut b = k1;
    v[0] = k0;
    for n in 1..len {
        v[n] = b;
        let c = b * (F::cast_from(2 * n + 1) * s) / x + a * (s * s);
        a = b;
        b = c;
    }
    if comptime!(derivatives) {
        let mut up = k1;
        if len > 1 {
            up = v[1];
        }
        d[0] = (zero - up) / s;
        for n in 1..len {
            d[n] = (zero - v[n - 1] * s) - v[n] * F::cast_from(n + 1) / x;
        }
    }
}

// --- P2L (Helmholtz CH7.3b) -------------------------------------------------------------

/// P2L in the cube layout: one cube per target box (row r is box `first_box + r` of `level`),
/// its X-list leaves' points staged entry by entry in tiles, coefficient owners by order (as
/// P2M); the cube at z the vector (complex path) or the charge column (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_if,
    reason = "a kernel's arguments are its buffers and scalars, #[cube] code has no iterators, and \
              a comptime condition stays apart from a run-time one"
)]
fn helmholtz_p2l_kernel<F: Float + LaunchArg>(
    row_offsets: &[u32],
    entries: &[u32],
    boxes: &[u32],
    leaves: &[u32],
    source_offsets: &[u32],
    sources: &[F],
    out: &mut [F],
    box_base: u32,
    level: u32,
    first_box: u32,
    source_base: u32,
    out_base: u32,
    nrows: u32,
    columns: u32,
    degree: u32,
    stride: u32,
    block: u32,
    k_re: F,
    k_im: F,
    scale: F,
    damping: F,
    four_pi: F,
    y00: F,
    tau: F,
    big: F,
    min: F,
    #[comptime] units: usize,
    #[comptime] tile: usize,
    #[comptime] cap: usize,
    #[comptime] yukawa: bool,
    #[comptime] complex: bool,
    #[comptime] charges: bool,
    #[comptime] dipoles: bool,
) {
    let mut w_re = Shared::<[F]>::new_slice(tile * cap);
    let mut w_im = Shared::<[F]>::new_slice(tile * cap);
    let mut dg = Shared::<[F]>::new_slice(tile * cap);
    let mut cm = Shared::<[F]>::new_slice(tile * cap);
    let mut sm = Shared::<[F]>::new_slice(tile * cap);
    let mut ct = Shared::<[F]>::new_slice(tile);
    // The dipole pass's tₙ and per point W d_θ and W d_φ (its Aₙ in w_re and w_im).
    let mut t_re = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * cap } else { 1 }));
    let mut t_im = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * cap } else { 1 }));
    let mut pq = Shared::<[F]>::new_slice(comptime!(if dipoles { tile * 4 } else { 1 }));
    let mut hr = Array::<F>::new(cap);
    let mut hi = Array::<F>::new(cap);
    let mut unused = Array::<F>::new(1usize);
    let mut unused2 = Array::<F>::new(1usize);
    let mut dhr = Array::<F>::new(comptime!(if dipoles { cap } else { 1 }));
    let mut dhi = Array::<F>::new(comptime!(if dipoles { cap } else { 1 }));
    let mut moment = Array::<F>::new(6usize);
    let mut dir = Array::<F>::new(4usize);
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let s = F::cast_from(scale);
    let beta = F::cast_from(damping);
    let four_pi = F::cast_from(four_pi);
    let y00 = F::cast_from(y00);
    let tau = F::cast_from(tau);
    let big = F::cast_from(big);
    let min = F::cast_from(min);
    // 4π ik̂ (4πκ̂ on Yukawa's path).
    let f_re = zero - four_pi * k_im;
    let f_im = four_pi * k_re;
    let u = UNIT_POS as usize;
    let v = CUBE_POS_Z as usize;
    let row = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let p = degree as usize;
    let w = columns as usize;
    let stride = stride as usize;
    let mut q_col = v;
    let mut first = out_base as usize + row * block as usize + v * stride;
    if !yukawa {
        first = out_base as usize + row * block as usize + v * 2 * stride;
        if complex {
            q_col = 2 * v;
        }
    }
    // The values per point: the triple, the w charges, the 3w moment values.
    let mut charge_values = 0usize;
    if charges {
        charge_values = w;
    }
    let mut point_size = 3 + charge_values;
    if dipoles {
        point_size += 3 * w;
    }
    // The row condition is the same for every unit of the cube.
    if row < nrows as usize {
        let t = box_base as usize + first_box as usize + row;
        let t0 = boxes[3 * t];
        let t1 = boxes[3 * t + 1];
        let t2 = boxes[3 * t + 2];
        for e in row_offsets[row] as usize..row_offsets[row + 1] as usize {
            let leaf = entries[e] as usize;
            let ls = leaves[4 * leaf];
            // ĉ(t|s) and r̂(t|s), exact, in the leaf's units.
            let c0 = crate::frame::centre::<F>(level, t0, ls, leaves[4 * leaf + 1]);
            let c1 = crate::frame::centre::<F>(level, t1, ls, leaves[4 * leaf + 2]);
            let c2 = crate::frame::centre::<F>(level, t2, ls, leaves[4 * leaf + 3]);
            let ratio = crate::frame::ratio::<F>(level, ls);
            let p_first = source_offsets[leaf] as usize;
            let n_s = source_offsets[leaf + 1] as usize - p_first;
            let chunk = source_base as usize + point_size * p_first;
            let mut k0 = 0usize;
            if !charges {
                k0 = n_s;
            }
            while k0 < n_s {
                let mut count = n_s - k0;
                if count > tile {
                    count = tile;
                }
                if u < count {
                    let j = k0 + u;
                    let x = sources[chunk + 3 * j] - c0;
                    let y = sources[chunk + 3 * j + 1] - c1;
                    let z = sources[chunk + 3 * j + 2] - c2;
                    directions::<F>(x, y, z, &mut dir, big, min);
                    let r = F::sqrt(x * x + y * y + z * z);
                    // The charges in the box's units: q r̂(t|s), exact.
                    let qa = sources[chunk + 3 * n_s + j * w + q_col] * ratio;
                    let mut qb = zero;
                    if complex {
                        qb = sources[chunk + 3 * n_s + j * w + q_col + 1] * ratio;
                    }
                    let at = u * cap;
                    let ex = F::exp(beta - k_im * r);
                    if yukawa {
                        modified_k::<F>(k_im * r, s, p + 1, &mut hr, &mut unused, false);
                        let wq = four_pi * k_im * qa * ex;
                        for n in 0..p + 1 {
                            w_re[at + n] = wq * hr[n];
                            w_im[at + n] = zero;
                        }
                    } else {
                        hankel_h::<F>(
                            k_re * r,
                            k_im * r,
                            s,
                            p + 1,
                            &mut hr,
                            &mut hi,
                            &mut unused,
                            &mut unused2,
                            false,
                        );
                        // (4π ik̂ q) e, then times ĥₙ.
                        let fqr = (f_re * qa - f_im * qb) * ex;
                        let fqi = (f_re * qb + f_im * qa) * ex;
                        for n in 0..p + 1 {
                            w_re[at + n] = fqr * hr[n] - fqi * hi[n];
                            w_im[at + n] = fqr * hi[n] + fqi * hr[n];
                        }
                    }
                    let st = dir[1];
                    let cp = dir[2];
                    let sp = dir[3];
                    let mut diag = y00;
                    let mut cos_m = one;
                    let mut sin_m = zero;
                    dg[at] = diag;
                    cm[at] = cos_m;
                    sm[at] = sin_m;
                    for m in 1..p + 1 {
                        let next = diagonal_factor::<F>(m) * st * diag;
                        diag = select(F::abs(next) < tau, zero, next);
                        let c = cos_m;
                        let sn = sin_m;
                        cos_m = c * cp - sn * sp;
                        sin_m = sn * cp + c * sp;
                        dg[at + m] = diag;
                        cm[at + m] = cos_m;
                        sm[at + m] = sin_m;
                    }
                    ct[u] = dir[0];
                }
                sync_cube();
                let mut m = u;
                while m <= p {
                    for i in 0..count {
                        let at = i * cap;
                        let cos_theta = ct[i];
                        let cos_m = cm[at + m];
                        let sin_m = sm[at + m];
                        let mut two_back = zero;
                        let mut one_back = zero;
                        for n in m..p + 1 {
                            let mut qn = dg[at + m];
                            if n == m + 1 {
                                qn = F::sqrt(F::cast_from(2 * m + 3)) * cos_theta * one_back;
                            } else if n > m + 1 {
                                qn = step_a::<F>(n, m) * cos_theta * one_back
                                    - step_b::<F>(n, m) * two_back;
                            }
                            two_back = one_back;
                            one_back = qn;
                            let wr = w_re[at + n];
                            let wi = w_im[at + n];
                            let pos = first + n * n + n + m;
                            let y_pos = qn * cos_m;
                            out[pos] += wr * y_pos;
                            if !yukawa {
                                out[pos + stride] += wi * y_pos;
                            }
                            if m > 0 {
                                let neg = first + n * n + n - m;
                                let y_neg = qn * sin_m;
                                out[neg] += wr * y_neg;
                                if !yukawa {
                                    out[neg + stride] += wi * y_neg;
                                }
                            }
                        }
                    }
                    m += units;
                }
                sync_cube();
                k0 += tile;
            }
            // The entry's moments, after its charges: d̂ r̂(t|s) in the box's units, exact.
            if dipoles {
                let moments = chunk + (3 + charge_values) * n_s;
                let mut k0 = 0usize;
                while k0 < n_s {
                    let mut count = n_s - k0;
                    if count > tile {
                        count = tile;
                    }
                    if u < count {
                        let j = k0 + u;
                        let x = sources[chunk + 3 * j] - c0;
                        let y = sources[chunk + 3 * j + 1] - c1;
                        let z = sources[chunk + 3 * j + 2] - c2;
                        directions::<F>(x, y, z, &mut dir, big, min);
                        let r = F::sqrt(x * x + y * y + z * z);
                        let m_at = moments + 3 * w * j + q_col;
                        for a in 0..3usize {
                            moment[2 * a] = sources[m_at + a * w] * ratio;
                            moment[2 * a + 1] = zero;
                            if complex {
                                moment[2 * a + 1] = sources[m_at + a * w + 1] * ratio;
                            }
                        }
                        let at = u * cap;
                        let ex = F::exp(beta - k_im * r);
                        if yukawa {
                            modified_k::<F>(k_im * r, s, p + 1, &mut hr, &mut dhr, true);
                            let wq = four_pi * k_im * ex;
                            stage_dipole::<F>(
                                &hr,
                                &hi,
                                &dhr,
                                &dhi,
                                p,
                                at,
                                &dir,
                                r,
                                &moment,
                                wq,
                                zero,
                                wq * k_im,
                                zero,
                                zero,
                                zero,
                                u,
                                &mut w_re,
                                &mut w_im,
                                &mut t_re,
                                &mut t_im,
                                &mut pq,
                                true,
                            );
                        } else {
                            hankel_h::<F>(
                                k_re * r,
                                k_im * r,
                                s,
                                p + 1,
                                &mut hr,
                                &mut hi,
                                &mut dhr,
                                &mut dhi,
                                true,
                            );
                            // W = (4π ik̂) e, and W k̂.
                            let wr = f_re * ex;
                            let wi = f_im * ex;
                            stage_dipole::<F>(
                                &hr,
                                &hi,
                                &dhr,
                                &dhi,
                                p,
                                at,
                                &dir,
                                r,
                                &moment,
                                wr,
                                wi,
                                wr * k_re - wi * k_im,
                                wr * k_im + wi * k_re,
                                zero,
                                zero,
                                u,
                                &mut w_re,
                                &mut w_im,
                                &mut t_re,
                                &mut t_im,
                                &mut pq,
                                false,
                            );
                        }
                        stage_angles::<F>(
                            &dir, p, at, u, y00, tau, &mut dg, &mut cm, &mut sm, &mut ct,
                        );
                    }
                    sync_cube();
                    let mut m = u;
                    while m <= p {
                        for i in 0..count {
                            add_dipole_order::<F>(
                                out,
                                first,
                                stride,
                                p,
                                m,
                                i * cap,
                                i,
                                ct[i],
                                tau,
                                &dg,
                                &cm,
                                &sm,
                                &w_re,
                                &w_im,
                                &t_re,
                                &t_im,
                                &pq,
                                !yukawa,
                                yukawa,
                            );
                        }
                        m += units;
                    }
                    sync_cube();
                    k0 += tile;
                }
            }
        }
    }
}

// --- M2P (Helmholtz CH7.3b) -------------------------------------------------------------

/// M2P in the cube layout: one cube per target leaf (row r is leaf `first_leaf + r`), a unit
/// per target, the W-list boxes of `box_level` in row order (as L2P); the cube at z the vector
/// (complex path) or the column (`yukawa`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::collapsible_if,
    reason = "a kernel's arguments are its buffers and scalars, #[cube] code has no iterators, and \
              a comptime condition stays apart from a run-time one"
)]
fn helmholtz_m2p_kernel<F: Float + LaunchArg>(
    row_offsets: &[u32],
    entries: &[u32],
    boxes: &[u32],
    leaves: &[u32],
    target_offsets: &[u32],
    target_input: &[F],
    multipoles: &[F],
    out: &mut [F],
    box_base: u32,
    box_level: u32,
    input_base: u32,
    multipole_base: u32,
    out_base: u32,
    first_leaf: u32,
    nrows: u32,
    out_columns: u32,
    degree: u32,
    stride: u32,
    block: u32,
    k_re: F,
    k_im: F,
    scale: F,
    damping: F,
    four_pi: F,
    y00: F,
    tau: F,
    big: F,
    min: F,
    #[comptime] units: usize,
    #[comptime] cap: usize,
    #[comptime] yukawa: bool,
    #[comptime] two_planes: bool,
    #[comptime] gradients: bool,
) {
    let mut jr = Array::<F>::new(cap);
    let mut ji = Array::<F>::new(cap);
    let mut djr = Array::<F>::new(cap);
    let mut dji = Array::<F>::new(cap);
    let mut val_r = Array::<F>::new(cap);
    let mut val_i = Array::<F>::new(cap);
    let mut th_r = Array::<F>::new(cap);
    let mut th_i = Array::<F>::new(cap);
    let mut ph_r = Array::<F>::new(cap);
    let mut ph_i = Array::<F>::new(cap);
    let mut dir = Array::<F>::new(4usize);
    let zero = F::new(0.0f32);
    let one = F::new(1.0f32);
    let k_re = F::cast_from(k_re);
    let k_im = F::cast_from(k_im);
    let s = F::cast_from(scale);
    let beta = F::cast_from(damping);
    let four_pi = F::cast_from(four_pi);
    let y00 = F::cast_from(y00);
    let tau = F::cast_from(tau);
    let big = F::cast_from(big);
    let min = F::cast_from(min);
    let f_re = zero - four_pi * k_im;
    let f_im = four_pi * k_re;
    let u = UNIT_POS as usize;
    let v = CUBE_POS_Z as usize;
    let row = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    let p = degree as usize;
    let o = out_columns as usize;
    let stride = stride as usize;
    if row < nrows as usize {
        let t_leaf = first_leaf as usize + row;
        let lt = leaves[4 * t_leaf];
        let t0 = leaves[4 * t_leaf + 1];
        let t1 = leaves[4 * t_leaf + 2];
        let t2 = leaves[4 * t_leaf + 3];
        let t_first = target_offsets[t_leaf] as usize;
        let n_t = target_offsets[t_leaf + 1] as usize - t_first;
        let mut per_point = o;
        if gradients {
            per_point = 4 * o;
        }
        let chunk = out_base as usize + per_point * t_first;
        let mut out_col = v;
        let mut planes = 1usize;
        if !yukawa {
            out_col = 2 * v;
            if two_planes {
                planes = 2usize;
            }
        }
        let mut t = u;
        while t < n_t {
            let x0 = target_input[input_base as usize + 3 * (t_first + t)];
            let x1 = target_input[input_base as usize + 3 * (t_first + t) + 1];
            let x2 = target_input[input_base as usize + 3 * (t_first + t) + 2];
            let mut phi_r = zero;
            let mut phi_i = zero;
            let mut g0r = zero;
            let mut g0i = zero;
            let mut g1r = zero;
            let mut g1i = zero;
            let mut g2r = zero;
            let mut g2i = zero;
            for e in row_offsets[row] as usize..row_offsets[row + 1] as usize {
                let b = entries[e] as usize;
                let bb = box_base as usize + b;
                // v = x − ĉ(s|t), exact frame, in the leaf's units.
                let x = x0 - crate::frame::centre::<F>(box_level, boxes[3 * bb], lt, t0);
                let y = x1 - crate::frame::centre::<F>(box_level, boxes[3 * bb + 1], lt, t1);
                let z = x2 - crate::frame::centre::<F>(box_level, boxes[3 * bb + 2], lt, t2);
                directions::<F>(x, y, z, &mut dir, big, min);
                let cos_theta = dir[0];
                let st = dir[1];
                let cp = dir[2];
                let sp = dir[3];
                let r = F::sqrt(x * x + y * y + z * z);
                let base = multipole_base as usize + b * block as usize + v * planes * stride;
                let ex = F::exp(beta - k_im * r);
                if yukawa {
                    modified_k::<F>(k_im * r, s, p + 1, &mut jr, &mut djr, gradients);
                } else {
                    hankel_h::<F>(
                        k_re * r,
                        k_im * r,
                        s,
                        p + 1,
                        &mut jr,
                        &mut ji,
                        &mut djr,
                        &mut dji,
                        gradients,
                    );
                }
                for n in 0..p + 1 {
                    val_r[n] = zero;
                    val_i[n] = zero;
                    th_r[n] = zero;
                    th_i[n] = zero;
                    ph_r[n] = zero;
                    ph_i[n] = zero;
                }
                let first_diag = diagonal_factor::<F>(1usize) * st * y00;
                let diag1 = select(F::abs(first_diag) < tau, zero, first_diag);
                let mut a2 = zero;
                let mut a1 = zero;
                let mut b2 = zero;
                let mut b1 = zero;
                for n in 0..p + 1 {
                    let mut q0 = y00;
                    if n == 1 {
                        q0 = F::sqrt(F::new(3.0f32)) * cos_theta * a1;
                    } else if n > 1 {
                        q0 = step_a::<F>(n, 0usize) * cos_theta * a1 - step_b::<F>(n, 0usize) * a2;
                    }
                    a2 = a1;
                    a1 = q0;
                    let cr = multipoles[base + n * n + n];
                    let mut ci = zero;
                    if !yukawa {
                        if two_planes {
                            ci = multipoles[base + stride + n * n + n];
                        }
                    }
                    val_r[n] += q0 * cr;
                    val_i[n] += q0 * ci;
                    if gradients {
                        if n >= 1 {
                            let mut q1 = diag1;
                            if n == 2 {
                                q1 = F::sqrt(F::new(5.0f32)) * cos_theta * b1;
                            } else if n > 2 {
                                q1 = step_a::<F>(n, 1usize) * cos_theta * b1
                                    - step_b::<F>(n, 1usize) * b2;
                            }
                            b2 = b1;
                            b1 = q1;
                            let ladder = F::sqrt(F::cast_from(n * (n + 1)) / F::new(2.0f32));
                            let d0 = zero - ladder * q1;
                            th_r[n] += d0 * cr;
                            th_i[n] += d0 * ci;
                        }
                    }
                }
                let mut diag = y00;
                let mut cos_m = one;
                let mut sin_m = zero;
                for m in 1..p + 1 {
                    let dm = diagonal_factor::<F>(m);
                    let over = dm * diag;
                    let u_start = select(F::abs(over) < tau, zero, over);
                    let next = dm * st * diag;
                    diag = select(F::abs(next) < tau, zero, next);
                    let c = cos_m;
                    let sn = sin_m;
                    cos_m = c * cp - sn * sp;
                    sin_m = sn * cp + c * sp;
                    let mf = F::cast_from(m);
                    let mut q2 = zero;
                    let mut q1 = zero;
                    let mut u2 = zero;
                    let mut u1 = zero;
                    for n in m..p + 1 {
                        let mut qn = diag;
                        let mut un = u_start;
                        if n == m + 1 {
                            let f = F::sqrt(F::cast_from(2 * m + 3));
                            qn = f * cos_theta * q1;
                            un = f * cos_theta * u1;
                        } else if n > m + 1 {
                            let a = step_a::<F>(n, m);
                            let bb2 = step_b::<F>(n, m);
                            qn = a * cos_theta * q1 - bb2 * q2;
                            un = a * cos_theta * u1 - bb2 * u2;
                        }
                        let u_prev = u1;
                        q2 = q1;
                        q1 = qn;
                        u2 = u1;
                        u1 = un;
                        let pos = base + n * n + n + m;
                        let neg = base + n * n + n - m;
                        let pr = multipoles[pos];
                        let nr = multipoles[neg];
                        let mut pi = zero;
                        let mut ni = zero;
                        if !yukawa {
                            if two_planes {
                                pi = multipoles[pos + stride];
                                ni = multipoles[neg + stride];
                            }
                        }
                        let ar = pr * cos_m + nr * sin_m;
                        let ai = pi * cos_m + ni * sin_m;
                        val_r[n] += qn * ar;
                        val_i[n] += qn * ai;
                        if gradients {
                            let mut dth = F::cast_from(n) * cos_theta * un;
                            if n > m {
                                dth -= over_sin_c::<F>(n, m) * u_prev;
                            }
                            let br = nr * cos_m - pr * sin_m;
                            let bi = ni * cos_m - pi * sin_m;
                            th_r[n] += dth * ar;
                            th_i[n] += dth * ai;
                            let wm = mf * un;
                            ph_r[n] += wm * br;
                            ph_i[n] += wm * bi;
                        }
                    }
                }
                let mut fr = zero;
                let mut fi = zero;
                let mut rad_r = zero;
                let mut rad_i = zero;
                let mut pol_r = zero;
                let mut pol_i = zero;
                let mut az_r = zero;
                let mut az_i = zero;
                let inv_r = one / select(r > zero, r, one);
                for n in 0..p + 1 {
                    let vr = val_r[n];
                    let vi = val_i[n];
                    if yukawa {
                        fr += jr[n] * vr;
                    } else {
                        fr += jr[n] * vr - ji[n] * vi;
                        fi += jr[n] * vi + ji[n] * vr;
                    }
                    if gradients {
                        let tr = jr[n] * inv_r;
                        let mut ti = zero;
                        if !yukawa {
                            ti = ji[n] * inv_r;
                        }
                        let hr = th_r[n];
                        let hi = th_i[n];
                        let wr = ph_r[n];
                        let wi = ph_i[n];
                        if yukawa {
                            rad_r += djr[n] * vr;
                            pol_r += tr * hr;
                            az_r += tr * wr;
                        } else {
                            rad_r += djr[n] * vr - dji[n] * vi;
                            rad_i += djr[n] * vi + dji[n] * vr;
                            pol_r += tr * hr - ti * hi;
                            pol_i += tr * hi + ti * hr;
                            az_r += tr * wr - ti * wi;
                            az_i += tr * wi + ti * wr;
                        }
                    }
                }
                // The scale 4π ik̂ e (4πκ̂ e on Yukawa's path).
                let mut sc_r = f_re * ex;
                let mut sc_i = f_im * ex;
                if yukawa {
                    sc_r = four_pi * k_im * ex;
                    sc_i = zero;
                }
                phi_r += fr * sc_r - fi * sc_i;
                phi_i += fr * sc_i + fi * sc_r;
                if gradients {
                    let mut kr_r = k_re * rad_r - k_im * rad_i;
                    let mut kr_i = k_re * rad_i + k_im * rad_r;
                    if yukawa {
                        kr_r = k_im * rad_r;
                        kr_i = zero;
                    }
                    let a0 = st * cp;
                    let a1c = cos_theta * cp;
                    let a2c = st * sp;
                    let a3 = cos_theta * sp;
                    let c0r = kr_r * a0 + pol_r * a1c + az_r * (zero - sp);
                    let c0i = kr_i * a0 + pol_i * a1c + az_i * (zero - sp);
                    let c1r = kr_r * a2c + pol_r * a3 + az_r * cp;
                    let c1i = kr_i * a2c + pol_i * a3 + az_i * cp;
                    let c2r = kr_r * cos_theta + pol_r * (zero - st);
                    let c2i = kr_i * cos_theta + pol_i * (zero - st);
                    g0r += c0r * sc_r - c0i * sc_i;
                    g0i += c0r * sc_i + c0i * sc_r;
                    g1r += c1r * sc_r - c1i * sc_i;
                    g1i += c1r * sc_i + c1i * sc_r;
                    g2r += c2r * sc_r - c2i * sc_i;
                    g2i += c2r * sc_i + c2i * sc_r;
                }
            }
            let phi_at = chunk + out_col * n_t + t;
            out[phi_at] += phi_r;
            if !yukawa {
                out[phi_at + n_t] += phi_i;
            }
            if gradients {
                let g_at = chunk + o * n_t + 3 * (out_col * n_t + t);
                out[g_at] += g0r;
                out[g_at + 1] += g1r;
                out[g_at + 2] += g2r;
                if !yukawa {
                    let g_im = g_at + 3 * n_t;
                    out[g_im] += g0i;
                    out[g_im + 1] += g1i;
                    out[g_im + 2] += g2i;
                }
            }
            t += units;
        }
    }
}

// --- Launch ------------------------------------------------------------------------------

/// 1/√(4π) in f64, the harmonics' Y₀⁰ (`LeafHarmonics::new`'s).
fn y00() -> f64 {
    1.0 / (4.0 * core::f64::consts::PI).sqrt()
}

/// Checks the level and the degrees.
fn check_level(what: &str, level: HelmholtzLeafLevel, p: usize, q: usize) {
    assert!(
        level.scale > 0.0 && level.scale <= 1.0,
        "{what}: the scale {} outside (0, 1]",
        level.scale
    );
    assert!(
        level.damping.is_finite() && level.damping >= 0.0,
        "{what}: the damping {} is not finite and non-negative",
        level.damping
    );
    assert!(q >= p, "{what}: the stride degree {q} below the degree {p}");
}

/// Checks the source store against its kind (Helmholtz CH7.3c): one vector with dipoles on the
/// complex path, and 3 + w (charges) + 3w (dipoles) values per point, w the charge columns.
fn check_sources(
    what: &str,
    kind: HelmholtzLeafKind,
    source_kind: SourceKind,
    len: usize,
    points: usize,
) {
    if let HelmholtzLeafKind::Complex { vectors, .. } = kind {
        assert!(
            vectors == 1 || !source_kind.has_dipoles(),
            "{what}: {source_kind} with {vectors} vectors: dipoles carry one set of strengths"
        );
    }
    let w = kind.charge_columns();
    let point_size = source_point_size(source_kind, w);
    assert_eq!(
        len,
        point_size * points,
        "{what}: the source store holds {point_size} values per point ({source_kind})"
    );
}

/// The values per source point: the triple, then w charges and 3w moment values as present.
fn source_point_size(source_kind: SourceKind, w: usize) -> usize {
    3 + if source_kind.has_charges() { w } else { 0 }
        + if source_kind.has_dipoles() { 3 * w } else { 0 }
}

/// One level's Helmholtz P2M: adds the stored multipoles of the rows' leaves' points into
/// `multipoles` (module documentation), in `layout`. `multipoles` holds one block per row
/// (box): m expansions (Yukawa: w) of [`HelmholtzLeafKind::multipole_planes`] planes of
/// (q + 1)² values. One launch, whose cubes along z are the vectors (or Yukawa's columns); a call
/// without rows or entries launches nothing. It allocates nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f64 on a device without it (Metal; f32 since
/// Helmholtz CH7.7);
/// [`KernelError::UnsupportedLayout`] for a degree above
/// [`HELMHOLTZ_LEAF_MAX_DEGREE`], or a cube or tile the device cannot run.
///
/// # Panics
///
/// If an entry addresses no leaf of the source offsets, the path has no columns or other than
/// one or two charge columns per vector, a one-plane multipole has complex charges or complex
/// k, k̂ is not finite or has a negative part, the level's scale is outside (0, 1] or its damping
/// negative, q < p, dipoles come with more than one vector on the complex path, or a store does
/// not hold its values: 3 + w per source point with charges, 3 + 3w with dipoles, 3 + 4w with both
/// (w the charge columns), a block per row in the multipoles.
pub fn helmholtz_p2m<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    inputs: &HelmholtzP2mInputs<'_, T>,
    multipoles: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzP2mInputs {
        view,
        source_offsets,
        sources,
        source_kind,
        kind,
        level,
        degree: p,
        stride_degree: q,
    } = *inputs;
    for owner in [
        view.row_offsets().device(),
        view.entries().device(),
        source_offsets.buffer().as_slice().device(),
        sources.device(),
        multipoles.device(),
    ] {
        device.check_owner(owner)?;
    }
    device.require(T::FLOAT)?;
    let info = device.info().clone();
    let (units, tile) = check_layout(&info, layout, p, true, source_kind.has_dipoles())?;
    kind.check("helmholtz_p2m", true);
    check_level("helmholtz_p2m", level, p, q);
    let nrows = view.nrows();
    assert!(
        view.is_empty() || view.entries().bound() <= source_offsets.nleaves() as u64,
        "helmholtz_p2m: entries up to {} for {} source leaves",
        view.entries().bound().saturating_sub(1),
        source_offsets.nleaves()
    );
    let w = kind.charge_columns();
    check_sources(
        "helmholtz_p2m",
        kind,
        source_kind,
        sources.len(),
        source_offsets.total(),
    );
    let stride = (q + 1) * (q + 1);
    let block = kind.launches() * kind.multipole_planes() * stride;
    assert_eq!(
        multipoles.len(),
        block * nrows,
        "helmholtz_p2m: the multipoles hold {block} values per box"
    );
    if nrows == 0 || view.is_empty() {
        return Ok(());
    }
    assert!(
        u32::try_from(multipoles.offset() + multipoles.len()).is_ok()
            && u32::try_from(sources.offset() + sources.len()).is_ok(),
        "helmholtz_p2m: the stores exceed the 32-bit index range"
    );
    let cap = capacity(p);
    let (cubes_x, cubes_y) = cube_grid(&info, nrows);
    let launches = u32::try_from(kind.launches()).expect("the vectors fit in u32");
    let [k_re, k_im] = kind.k();
    let (complex, yukawa, two_planes) = match kind {
        HelmholtzLeafKind::Complex {
            charges,
            multipole_planes,
            ..
        } => (charges == 2, false, multipole_planes == 2),
        HelmholtzLeafKind::Yukawa { .. } => (false, true, false),
    };
    let (ro, ro_len) = view.row_offsets().binding();
    let (en, en_len) = view.entries().binding();
    let (so, so_len) = source_offsets.buffer().as_slice().binding();
    let (sh, sh_len) = sources.binding();
    let (oh, oh_len) = multipoles.binding();
    let client = device.client().clone();
    let thresholds = Thresholds::of::<T>();
    // SAFETY: every handle is a whole buffer with its element count, as `from_raw_parts`
    // requires. The kernel reads row offsets r and r + 1 of rows r < nrows (the view has
    // nrows + 1, validated CSR) and their entries, each a leaf below the source offsets' bound
    // (asserted), and the offsets at j and j + 1. Offsets are validated CSR (`PointOffsets`),
    // so each leaf's chunk of s n values (s = 3 + w, 3 + 3w or 3 + 4w by the source kind) lies
    // within the source store, whose length was asserted against the total; the cube's charge
    // column (and its imaginary part) lies below w (c v + a < c m = w, or v < w on Yukawa's
    // path, v below the z extent), and point j's moment values at 3w j + w a + column (a < 3)
    // within the chunk's 3w n moments (dipoles have one vector on the complex path). The coefficients
    // of row r, vector v, plane a and slot n² + n ± m (n ≤ p ≤ q) lie at
    // offset + r block + (v planes + a) (q + 1)² + slot < offset + nrows block, the length
    // asserted. Shared memory holds tile · cap values per array, two more and 4 values with dipoles (three of one value without; 24 B, not counted) (checked against the device
    // with the layout); a unit below the tile writes its own region, the owners read after
    // `sync_cube`, and each owner writes only the slots of its orders. The local arrays hold
    // cap ≥ p + 2 values (`capacity`), Miller's ratios and values at most p + 1 of them. Rows
    // at or past nrows (a 2-D grid) do nothing.
    unsafe {
        helmholtz_p2m_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(ro, ro_len),
            BufferArg::from_raw_parts(en, en_len),
            BufferArg::from_raw_parts(so, so_len),
            BufferArg::from_raw_parts(sh, sh_len),
            BufferArg::from_raw_parts(oh, oh_len),
            sources.offset() as u32,
            multipoles.offset() as u32,
            nrows as u32,
            w as u32,
            p as u32,
            stride as u32,
            block as u32,
            T::round_from(k_re),
            T::round_from(k_im),
            T::round_from(level.scale),
            T::round_from(level.damping),
            T::round_from(y00()),
            T::round_from(thresholds.tau),
            T::round_from(thresholds.big),
            T::round_from(thresholds.min),
            T::round_from(thresholds.eps),
            T::round_from(GROWTH),
            units as usize,
            tile as usize,
            cap,
            yukawa,
            complex,
            two_planes,
            source_kind.has_charges(),
            source_kind.has_dipoles(),
        );
    }
    device.count_launch();
    Ok(())
}

/// One level's Helmholtz L2P: adds the potential (and with `gradients` the gradient) of each
/// row's boxes' locals at the row's targets into `target_output` (module documentation), in
/// `layout`. `locals` holds the level's blocks from `first_box` on: m locals (Yukawa: w) of
/// [`HelmholtzLeafKind::local_planes`] planes of (q + 1)² values each. `target_output` is the
/// target output store: per leaf of n points, o n values (o the
/// [`HelmholtzLeafKind::output_columns`]), or with gradients the o n potentials and then o n
/// triples. One launch, whose cubes along z are the vectors (or Yukawa's columns); a call without
/// rows or entries launches nothing. It allocates nothing.
///
/// # Errors
///
/// As [`helmholtz_p2m`] (the tile is not read).
///
/// # Panics
///
/// If the rows exceed the target leaves, an entry addresses a box at or above `first_box` plus the
/// locals' blocks (an entry below `first_box` adds nothing), there are entries but no block, the path
/// has no columns, k̂ is not finite or has a negative part, the level's scale is outside (0, 1] or
/// its damping negative, q < p, or a store does not hold its values: 3 per target point, a
/// whole number of blocks in the locals, o (4 o with gradients) per target point in the output.
pub fn helmholtz_l2p<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    gradients: bool,
    inputs: &HelmholtzL2pInputs<'_, T>,
    locals: DeviceSlice<'_, T>,
    target_output: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzL2pInputs {
        view,
        first_leaf,
        first_box,
        target_offsets,
        target_input,
        kind,
        level,
        degree: p,
        stride_degree: q,
    } = *inputs;
    for owner in [
        view.row_offsets().device(),
        view.entries().device(),
        target_offsets.buffer().as_slice().device(),
        target_input.device(),
        locals.device(),
        target_output.device(),
    ] {
        device.check_owner(owner)?;
    }
    device.require(T::FLOAT)?;
    let info = device.info().clone();
    let (units, _) = check_layout(&info, layout, p, false, false)?;
    kind.check("helmholtz_l2p", false);
    check_level("helmholtz_l2p", level, p, q);
    let nrows = view.nrows();
    assert!(
        first_leaf + nrows <= target_offsets.nleaves(),
        "helmholtz_l2p: rows {first_leaf}..{} for {} target leaves",
        first_leaf + nrows,
        target_offsets.nleaves()
    );
    let stride = (q + 1) * (q + 1);
    let block = kind.launches() * kind.local_planes() * stride;
    assert_eq!(
        locals.len() % block,
        0,
        "helmholtz_l2p: the locals hold whole blocks of {block} values"
    );
    let boxes = locals.len() / block;
    if !view.is_empty() {
        // An entry b < first_box + boxes addresses a block (the bound gives the top); an entry
        // below first_box is skipped in the kernel, which reads block first_box in its place and
        // discards it, so the locals must hold a block.
        assert!(
            boxes > 0,
            "helmholtz_l2p: entries without a block of locals"
        );
        assert!(
            view.entries().bound() <= (first_box + boxes) as u64,
            "helmholtz_l2p: entries up to {} for the locals of boxes {first_box}..{}",
            view.entries().bound().saturating_sub(1),
            first_box + boxes
        );
    }
    assert_eq!(
        target_input.len(),
        3 * target_offsets.total(),
        "helmholtz_l2p: the target input holds 3 values per point"
    );
    let o = kind.output_columns();
    let per_point = o * if gradients { 4 } else { 1 };
    assert_eq!(
        target_output.len(),
        per_point * target_offsets.total(),
        "helmholtz_l2p: the target output holds {per_point} values per point"
    );
    if nrows == 0 || view.is_empty() {
        return Ok(());
    }
    assert!(
        u32::try_from(first_leaf + nrows).is_ok()
            && u32::try_from(first_box + boxes).is_ok()
            && u32::try_from(locals.offset() + locals.len()).is_ok()
            && u32::try_from(target_input.offset() + target_input.len()).is_ok()
            && u32::try_from(target_output.offset() + target_output.len()).is_ok(),
        "helmholtz_l2p: rows or boxes exceed the 32-bit index range"
    );
    let cap = capacity(p);
    let (cubes_x, cubes_y) = cube_grid(&info, nrows);
    let launches = u32::try_from(kind.launches()).expect("the vectors fit in u32");
    let [k_re, k_im] = kind.k();
    let yukawa = matches!(kind, HelmholtzLeafKind::Yukawa { .. });
    let (ro, ro_len) = view.row_offsets().binding();
    let (en, en_len) = view.entries().binding();
    let (to, to_len) = target_offsets.buffer().as_slice().binding();
    let (ih, ih_len) = target_input.binding();
    let (lh, lh_len) = locals.binding();
    let (oh, oh_len) = target_output.binding();
    let client = device.client().clone();
    let thresholds = Thresholds::of::<T>();
    // SAFETY: every handle is a whole buffer with its element count, as `from_raw_parts`
    // requires. The kernel reads row offsets r and r + 1 of rows r < nrows (validated CSR) and
    // their entries b, each a box with first_box ≤ b < first_box + boxes: the top by the
    // view's bound (asserted); the kernel skips an entry below first_box, reading block first_box (boxes ≥ 1, asserted)
    // in its place and discarding the sums. The target offsets
    // at first_leaf + r + 1 ≤ nleaves (asserted), validated CSR, so each leaf's 3 n inputs and
    // per_point n outputs lie within their stores, whose lengths were asserted against the
    // totals; the cube's output columns lie below o (2v + 1 < 2m, or v < w). The coefficients of
    // box b, vector v, plane a < planes and slot n² + n ± m (n ≤ p ≤ q) lie at
    // offset + (b − first_box) block + (v planes + a) (q + 1)² + slot, within the locals. The local
    // arrays hold cap ≥ p + 2 values (`capacity`). Rows at or past nrows (a 2-D grid) do nothing.
    unsafe {
        helmholtz_l2p_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(ro, ro_len),
            BufferArg::from_raw_parts(en, en_len),
            BufferArg::from_raw_parts(to, to_len),
            BufferArg::from_raw_parts(ih, ih_len),
            BufferArg::from_raw_parts(lh, lh_len),
            BufferArg::from_raw_parts(oh, oh_len),
            target_input.offset() as u32,
            locals.offset() as u32,
            target_output.offset() as u32,
            first_leaf as u32,
            first_box as u32,
            nrows as u32,
            o as u32,
            p as u32,
            stride as u32,
            block as u32,
            T::round_from(k_re),
            T::round_from(k_im),
            T::round_from(level.scale),
            T::round_from(level.damping),
            T::round_from(y00()),
            T::round_from(thresholds.tau),
            T::round_from(thresholds.big),
            T::round_from(thresholds.min),
            T::round_from(thresholds.eps),
            T::round_from(GROWTH),
            units as usize,
            cap,
            yukawa,
            gradients,
        );
    }
    device.count_launch();
    Ok(())
}

/// The inputs of one level's Helmholtz P2L call ([`helmholtz_p2l`], Helmholtz CH7.3b).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzP2lInputs<'a, T: DeviceFloat> {
    /// Row r, box `first_box + r` of `box_level`: the leaves of its X list (on `box_level − 1`),
    /// in the order they are added.
    pub view: &'a IndexView,
    /// The level of the target boxes.
    pub box_level: usize,
    /// The box of row 0; rows are consecutive boxes of the level (its local window).
    pub first_box: usize,
    /// The index of every box of every level (the frames).
    pub boxes: &'a BoxCoordinates,
    /// The level and index of every leaf (the frames).
    pub leaves: &'a LeafCoordinates,
    /// The point offsets of the source store, by leaf.
    pub source_offsets: &'a PointOffsets,
    /// The source store, as [`HelmholtzP2mInputs::sources`].
    pub sources: DeviceSlice<'a, T>,
    /// The strengths of the source store (Helmholtz CH7.3c): charges, dipoles or both.
    pub source_kind: SourceKind,
    /// The path, its wavenumber k̂ in the X leaves' units (their level's) and its columns; the
    /// locals have 2 planes per vector (one per Yukawa column), whatever `multipole_planes`.
    pub kind: HelmholtzLeafKind,
    /// The stored form's s and β in the X leaves' units: `Level::new(k̂, r̂(t|s))`, r̂(t|s) = 1/2.
    pub level: HelmholtzLeafLevel,
    /// The degree p of the call.
    pub degree: usize,
    /// The degree q ≥ p of the stored planes.
    pub stride_degree: usize,
}

/// The inputs of one level's Helmholtz M2P call ([`helmholtz_m2p`], Helmholtz CH7.3b).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzM2pInputs<'a, T: DeviceFloat> {
    /// Row r, the target leaf `first_leaf + r`: the boxes of its W list (on `box_level`), as box
    /// indices of that level, in the order they are added.
    pub view: &'a IndexView,
    /// The level of the W boxes: the target leaves' level plus one.
    pub box_level: usize,
    /// The leaf of row 0; rows are consecutive leaves.
    pub first_leaf: usize,
    /// The index of every box of every level (the frames).
    pub boxes: &'a BoxCoordinates,
    /// The level and index of every leaf (the frames).
    pub leaves: &'a LeafCoordinates,
    /// The point offsets of the target input and output, by leaf.
    pub target_offsets: &'a PointOffsets,
    /// The target input: per leaf of n points, n leaf-scaled triples.
    pub target_input: DeviceSlice<'a, T>,
    /// The path, its wavenumber k̂ in the target leaves' units and its columns; the multipoles have
    /// [`HelmholtzLeafKind::multipole_planes`] planes per vector.
    pub kind: HelmholtzLeafKind,
    /// The stored form's s and β in the target leaves' units: `Level::new(k̂, r̂(s|t))`,
    /// r̂(s|t) = 1/2.
    pub level: HelmholtzLeafLevel,
    /// The degree p of the call (the W boxes' level's).
    pub degree: usize,
    /// The degree q ≥ p of the stored planes.
    pub stride_degree: usize,
}

/// 4π in f64, as the reference forms it (`4.0 · π`).
fn four_pi() -> f64 {
    4.0 * core::f64::consts::PI
}

/// One level's Helmholtz P2L (Helmholtz CH7.3b): adds the stored locals of the points of each
/// row's X-list leaves into `locals` (module documentation, "P2L and M2P"), in `layout`.
/// `locals` holds one block per row (box `first_box + r`): m locals of 2 planes (Yukawa: w of
/// one plane) of (q + 1)² values. One launch, whose cubes along z are the vectors (or Yukawa's columns);
/// a call without rows or entries launches nothing. It allocates nothing.
///
/// Every entry must lie on `box_level − 1`, the X list's level: `inputs.kind`'s k̂ and
/// `inputs.level` are that level's, in its units.
///
/// # Errors
///
/// As [`helmholtz_p2m`].
///
/// # Panics
///
/// If the rows exceed the level's boxes, an entry addresses no leaf of the source offsets or
/// the coordinates, the path has no columns or other than one or two charge columns per vector,
/// k̂ is zero, not finite or has a negative part, the level's scale is outside (0, 1] or its
/// damping negative, q < p, dipoles come with more than one vector on the complex path, or a
/// store does not hold its values (as [`helmholtz_p2m`]'s), a block per row in the locals.
pub fn helmholtz_p2l<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    inputs: &HelmholtzP2lInputs<'_, T>,
    locals: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzP2lInputs {
        view,
        box_level,
        first_box,
        boxes,
        leaves,
        source_offsets,
        sources,
        source_kind,
        kind,
        level,
        degree: p,
        stride_degree: q,
    } = *inputs;
    for owner in [
        view.row_offsets().device(),
        view.entries().device(),
        boxes.buffer().as_slice().device(),
        leaves.buffer().as_slice().device(),
        source_offsets.buffer().as_slice().device(),
        sources.device(),
        locals.device(),
    ] {
        device.check_owner(owner)?;
    }
    device.require(T::FLOAT)?;
    let info = device.info().clone();
    let (units, tile) = check_layout(&info, layout, p, true, source_kind.has_dipoles())?;
    kind.check("helmholtz_p2l", false);
    let [k_re0, k_im0] = kind.k();
    assert!(
        k_re0 > 0.0 || k_im0 > 0.0,
        "helmholtz_p2l: k̂ = 0: the singular functions need k̂ ≠ 0"
    );
    check_level("helmholtz_p2l", level, p, q);
    let nrows = view.nrows();
    assert!(
        box_level < boxes.nlevels() && first_box + nrows <= boxes.len(box_level),
        "helmholtz_p2l: rows {first_box}..{} for the boxes of level {box_level}",
        first_box + nrows
    );
    let nleaves = source_offsets.nleaves().min(leaves.len());
    assert!(
        view.is_empty() || view.entries().bound() <= nleaves as u64,
        "helmholtz_p2l: entries up to {} for {nleaves} leaves",
        view.entries().bound().saturating_sub(1)
    );
    let w = kind.charge_columns();
    check_sources(
        "helmholtz_p2l",
        kind,
        source_kind,
        sources.len(),
        source_offsets.total(),
    );
    let stride = (q + 1) * (q + 1);
    let block = kind.launches() * kind.local_planes() * stride;
    assert_eq!(
        locals.len(),
        block * nrows,
        "helmholtz_p2l: the locals hold {block} values per box"
    );
    if nrows == 0 || view.is_empty() {
        return Ok(());
    }
    assert!(
        u32::try_from(locals.offset() + locals.len()).is_ok()
            && u32::try_from(sources.offset() + sources.len()).is_ok()
            && u32::try_from(boxes.offset(box_level) + first_box + nrows).is_ok(),
        "helmholtz_p2l: the stores exceed the 32-bit index range"
    );
    let cap = capacity(p);
    let (cubes_x, cubes_y) = cube_grid(&info, nrows);
    let launches = u32::try_from(kind.launches()).expect("the vectors fit in u32");
    let [k_re, k_im] = kind.k();
    let (complex, yukawa) = match kind {
        HelmholtzLeafKind::Complex { charges, .. } => (charges == 2, false),
        HelmholtzLeafKind::Yukawa { .. } => (false, true),
    };
    let (ro, ro_len) = view.row_offsets().binding();
    let (en, en_len) = view.entries().binding();
    let (bx, bx_len) = boxes.buffer().as_slice().binding();
    let (lv, lv_len) = leaves.buffer().as_slice().binding();
    let (so, so_len) = source_offsets.buffer().as_slice().binding();
    let (sh, sh_len) = sources.binding();
    let (oh, oh_len) = locals.binding();
    let client = device.client().clone();
    let thresholds = Thresholds::of::<T>();
    // SAFETY: every handle is a whole buffer with its element count, as `from_raw_parts`
    // requires. The kernel reads row offsets r and r + 1 of rows r < nrows (validated CSR) and
    // their entries, each a leaf below the source offsets' and the coordinates' bounds (asserted):
    // its coordinates at 4 j + c and its offsets at j and j + 1. The row's box has coordinates at
    // 3 (offset(box_level) + first_box + r) + k, within the level's boxes (asserted). Offsets are
    // validated CSR, so each leaf's chunk of s n values (s by the source kind, as P2M's) lies
    // within the source store, whose length was asserted; the cube's charge column (and its
    // imaginary part) lies below w, and the moments as P2M's. The
    // coefficients of row r, vector v, plane a < planes and slot n² + n ± m (n ≤ p ≤ q) lie at
    // offset + r block + (v planes + a) (q + 1)² + slot < offset + nrows block, the length
    // asserted. Shared memory holds tile · cap values per array, two more and 4 values with dipoles (three of one value without; 24 B, not counted) (checked with the layout); units
    // below the tile write their own region, the owners read after `sync_cube`, and each owner
    // writes only the slots of its orders. The local arrays hold cap ≥ p + 2 values. Rows at or
    // past nrows do nothing.
    unsafe {
        helmholtz_p2l_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(ro, ro_len),
            BufferArg::from_raw_parts(en, en_len),
            BufferArg::from_raw_parts(bx, bx_len),
            BufferArg::from_raw_parts(lv, lv_len),
            BufferArg::from_raw_parts(so, so_len),
            BufferArg::from_raw_parts(sh, sh_len),
            BufferArg::from_raw_parts(oh, oh_len),
            boxes.offset(box_level) as u32,
            box_level as u32,
            first_box as u32,
            sources.offset() as u32,
            locals.offset() as u32,
            nrows as u32,
            w as u32,
            p as u32,
            stride as u32,
            block as u32,
            T::round_from(k_re),
            T::round_from(k_im),
            T::round_from(level.scale),
            T::round_from(level.damping),
            T::round_from(four_pi()),
            T::round_from(y00()),
            T::round_from(thresholds.tau),
            T::round_from(thresholds.big),
            T::round_from(thresholds.min),
            units as usize,
            tile as usize,
            cap,
            yukawa,
            complex,
            source_kind.has_charges(),
            source_kind.has_dipoles(),
        );
    }
    device.count_launch();
    Ok(())
}

/// One level's Helmholtz M2P (Helmholtz CH7.3b): adds the potential (and with `gradients` the
/// gradient) of each row's W-list multipoles at the row's targets into `target_output` (module
/// documentation, "P2L and M2P"), in `layout`. `multipoles` holds the multipoles of
/// `box_level`, a block per box from box 0: m expansions of
/// [`HelmholtzLeafKind::multipole_planes`] planes (Yukawa: w of 1) of (q + 1)² values.
/// `target_output` is as [`helmholtz_l2p`]'s. One launch; a call without rows or entries
/// launches nothing. It allocates nothing.
///
/// Every row's leaf must lie on `box_level − 1`, the W list's leaves' level: `inputs.kind`'s k̂ and
/// `inputs.level` are that level's, in its units.
///
/// # Errors
///
/// As [`helmholtz_p2m`] (the tile is not read).
///
/// # Panics
///
/// If the rows exceed the target leaves or the coordinates, an entry addresses no box of the
/// multipoles or the coordinates, the path has no columns, a one-plane multipole has complex
/// charges or complex k, k̂ is zero, not finite or has a negative part, the level's scale is outside
/// (0, 1] or its damping negative, q < p, or a store does not hold its values: 3 per target point,
/// a whole number of blocks in the multipoles, o (4 o with gradients) per target point in the
/// output.
pub fn helmholtz_m2p<T: DeviceFloat>(
    device: &mut Device,
    layout: LeafLayout,
    gradients: bool,
    inputs: &HelmholtzM2pInputs<'_, T>,
    multipoles: DeviceSlice<'_, T>,
    target_output: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzM2pInputs {
        view,
        box_level,
        first_leaf,
        boxes,
        leaves,
        target_offsets,
        target_input,
        kind,
        level,
        degree: p,
        stride_degree: q,
    } = *inputs;
    for owner in [
        view.row_offsets().device(),
        view.entries().device(),
        boxes.buffer().as_slice().device(),
        leaves.buffer().as_slice().device(),
        target_offsets.buffer().as_slice().device(),
        target_input.device(),
        multipoles.device(),
        target_output.device(),
    ] {
        device.check_owner(owner)?;
    }
    device.require(T::FLOAT)?;
    let info = device.info().clone();
    let (units, _) = check_layout(&info, layout, p, false, false)?;
    kind.check("helmholtz_m2p", true);
    let [k_re0, k_im0] = kind.k();
    assert!(
        k_re0 > 0.0 || k_im0 > 0.0,
        "helmholtz_m2p: k̂ = 0: the singular functions need k̂ ≠ 0"
    );
    check_level("helmholtz_m2p", level, p, q);
    let nrows = view.nrows();
    assert!(
        first_leaf + nrows <= target_offsets.nleaves() && first_leaf + nrows <= leaves.len(),
        "helmholtz_m2p: rows {first_leaf}..{} for {} target leaves and {} leaf coordinates",
        first_leaf + nrows,
        target_offsets.nleaves(),
        leaves.len()
    );
    let stride = (q + 1) * (q + 1);
    let block = kind.launches() * kind.multipole_planes() * stride;
    assert_eq!(
        multipoles.len() % block,
        0,
        "helmholtz_m2p: the multipoles hold whole blocks of {block} values"
    );
    assert!(
        box_level < boxes.nlevels(),
        "helmholtz_m2p: box level {box_level} of {} levels",
        boxes.nlevels()
    );
    let nboxes = (multipoles.len() / block).min(boxes.len(box_level));
    assert!(
        view.is_empty() || view.entries().bound() <= nboxes as u64,
        "helmholtz_m2p: entries up to {} for {nboxes} boxes of level {box_level}",
        view.entries().bound().saturating_sub(1)
    );
    assert_eq!(
        target_input.len(),
        3 * target_offsets.total(),
        "helmholtz_m2p: the target input holds 3 values per point"
    );
    let o = kind.output_columns();
    let per_point = o * if gradients { 4 } else { 1 };
    assert_eq!(
        target_output.len(),
        per_point * target_offsets.total(),
        "helmholtz_m2p: the target output holds {per_point} values per point"
    );
    if nrows == 0 || view.is_empty() {
        return Ok(());
    }
    assert!(
        u32::try_from(first_leaf + nrows).is_ok()
            && u32::try_from(multipoles.offset() + multipoles.len()).is_ok()
            && u32::try_from(target_input.offset() + target_input.len()).is_ok()
            && u32::try_from(target_output.offset() + target_output.len()).is_ok()
            && u32::try_from(boxes.offset(box_level) + nboxes).is_ok(),
        "helmholtz_m2p: rows or stores exceed the 32-bit index range"
    );
    let cap = capacity(p);
    let (cubes_x, cubes_y) = cube_grid(&info, nrows);
    let launches = u32::try_from(kind.launches()).expect("the vectors fit in u32");
    let [k_re, k_im] = kind.k();
    let yukawa = matches!(kind, HelmholtzLeafKind::Yukawa { .. });
    let two_planes = kind.multipole_planes() == 2;
    let (ro, ro_len) = view.row_offsets().binding();
    let (en, en_len) = view.entries().binding();
    let (bx, bx_len) = boxes.buffer().as_slice().binding();
    let (lv, lv_len) = leaves.buffer().as_slice().binding();
    let (to, to_len) = target_offsets.buffer().as_slice().binding();
    let (ih, ih_len) = target_input.binding();
    let (mh, mh_len) = multipoles.binding();
    let (oh, oh_len) = target_output.binding();
    let client = device.client().clone();
    let thresholds = Thresholds::of::<T>();
    // SAFETY: every handle is a whole buffer with its element count, as `from_raw_parts`
    // requires. The kernel reads row offsets r and r + 1 of rows r < nrows (validated CSR) and
    // their entries b, each below the multipoles' blocks and the level's boxes (asserted): the box
    // coordinates at 3 (offset(box_level) + b) + k and the coefficients of vector v, plane
    // a < planes and slot n² + n ± m (n ≤ p ≤ q) at offset + b block + (v planes + a) (q + 1)² +
    // slot, within the multipoles. The row's leaf first_leaf + r lies below the target offsets'
    // and the coordinates' bounds (asserted): its coordinates at 4 t + c, its offsets at t and
    // t + 1, validated CSR, so its 3 n inputs and per_point n outputs lie within their stores,
    // whose lengths were asserted; the cube's output columns lie below o. The local arrays hold
    // cap ≥ p + 2 values. Rows at or past nrows do nothing.
    unsafe {
        helmholtz_m2p_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(ro, ro_len),
            BufferArg::from_raw_parts(en, en_len),
            BufferArg::from_raw_parts(bx, bx_len),
            BufferArg::from_raw_parts(lv, lv_len),
            BufferArg::from_raw_parts(to, to_len),
            BufferArg::from_raw_parts(ih, ih_len),
            BufferArg::from_raw_parts(mh, mh_len),
            BufferArg::from_raw_parts(oh, oh_len),
            boxes.offset(box_level) as u32,
            box_level as u32,
            target_input.offset() as u32,
            multipoles.offset() as u32,
            target_output.offset() as u32,
            first_leaf as u32,
            nrows as u32,
            o as u32,
            p as u32,
            stride as u32,
            block as u32,
            T::round_from(k_re),
            T::round_from(k_im),
            T::round_from(level.scale),
            T::round_from(level.damping),
            T::round_from(four_pi()),
            T::round_from(y00()),
            T::round_from(thresholds.tau),
            T::round_from(thresholds.big),
            T::round_from(thresholds.min),
            units as usize,
            cap,
            yukawa,
            two_planes,
            gradients,
        );
    }
    device.count_launch();
    Ok(())
}
