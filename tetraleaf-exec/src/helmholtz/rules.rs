//! The Helmholtz family's constants and rule functions (Helmholtz CHA.5e; review 2026-12-03, P14):
//! the leaf rule of proposal §3.7 ([`D11_C_LEAF`], [`min_leaf_level`]), defined here, and the
//! constants and rules of the submodules that define them, re-exported: the degree rules
//! ([`degree()`], [`s7_degree`], the rules' terms), the builder's defaults and node budgets, the
//! cost tables per machine class and the near rules' crossovers ([`v_crossover`],
//! [`wx_crossovers`], …), the M2L rules ([`auto_batched_max_degree`], [`wave_level_choice`],
//! [`diagonal_beats_rcr`], …) and pruning's threshold. The parent module [`helmholtz`](super)
//! re-exports the types alone.
//!
//! The leaf rule (Helmholtz CH3.0b): every box that holds a point and is wider than c_leaf λ is
//! refined, in addition to the points-per-leaf rule; [`min_leaf_level`] gives the shallowest level
//! whose boxes are at most c_leaf λ wide (the module documentation of [`helmholtz`](super)).
//!
//! ```
//! use tetraleaf_exec::geometry::Domain;
//! use tetraleaf_exec::helmholtz::rules::{D11_C_LEAF, min_leaf_level};
//! use tetraleaf_exec::helmholtz::{Wavenumber, WavenumberKind};
//! use tetraleaf_octree::PhysicalBox;
//!
//! let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
//!
//! // kD = 500: λ = 2π/500 ≈ 0.0126, and level 7 has boxes 2⁻⁷ ≈ 0.0078 wide.
//! let k = Wavenumber::new(500.0, 0.0).unwrap();
//! assert_eq!(k.kind(), WavenumberKind::Real);
//! assert_eq!(min_leaf_level(&k, &domain, D11_C_LEAF), 7);
//!
//! // Yukawa: no wavelength, no rule.
//! let yukawa = Wavenumber::new(0.0, 500.0).unwrap();
//! assert_eq!(min_leaf_level(&yukawa, &domain, D11_C_LEAF), 0);
//! ```

use tetraleaf_octree::constants::DEEPEST_LEVEL;

use super::Wavenumber;
use crate::geometry::Domain;

pub use super::degree::{
    CH2_3D1_YUKAWA, CH2_3D2_YUKAWA, CH2_3H_COMPLEX, CH2_3I_SPARSE, CH2_3K_SPARSE, CH5_1B_COMPLEX,
    CH5_4B_COMPLEX, degree, s7_degree,
};
pub use super::fmm::{
    BUILD_LOAD_NEON, BUILD_LOAD_X86, DEFAULT_C_LEAF, DEFAULT_DENSE_NODE_BUDGET,
    DEFAULT_PLANE_WAVE_NODE_BUDGET, DEFAULT_RCR_NODE_BUDGET, F32_MIN_TOLERANCE,
    HELMHOLTZ_COST_CONSTANTS, HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86,
    TABLE_BUILD_COSTS_NEON, TABLE_BUILD_COSTS_X86, TOP_MAX_BOXES, TOP_NODE_BYTES, V_COSTS_NEON,
    V_COSTS_X86, V_P2P_POTENTIAL_SHARE, WX_COSTS_NEON, WX_COSTS_X86, YUKAWA_COSTS_AVX2,
    YUKAWA_COSTS_NEON, YUKAWA_COSTS_X86, YUKAWA_V_COSTS_NEON, YUKAWA_V_COSTS_X86,
    YUKAWA_WX_COSTS_NEON, YUKAWA_WX_COSTS_X86, build_load_factor, capped_threads,
    default_form_choice, default_max_points_per_leaf, default_points_per_thread,
    default_work_per_thread, dipole_prices_for, helmholtz_costs, helmholtz_costs_for,
    raised_crossover, table_build_costs, v_after_plan_crossover, v_costs, v_costs_for, v_crossover,
    work_capped_threads, wx_costs, wx_costs_for, wx_crossovers, yukawa_raised_crossover,
};
#[cfg(feature = "fftw")]
#[cfg_attr(docsrs, doc(cfg(feature = "fftw")))]
pub use super::operator::fftw_version;
pub use super::operator::{
    AUTO_BATCHED_MIN_TARGETS, AUTO_PLANE_WAVE_MAX_IM_KAPPA, AUTO_WAVE_FLOOR_FACTOR,
    AUTO_WAVE_FLOOR_MAX_TOLERANCE, DEFAULT_DENSE_BUDGET, DEFAULT_DIAGONAL_BUILD,
    DEFAULT_DIAGONAL_DAMPING, DEFAULT_RCR_BUFFER, DIAGONAL_AUTO_MIN_KA, DIAGONAL_COST_CONSTANTS,
    DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, DIAGONAL_F32_MIN_TOLERANCE, M2L_MIN_BLOCK_TARGETS,
    M2L_ROW_GROUP, MIN_BUFFER_BOXES, PLANE_WAVE_SOURCE_SHARE, RCR_PAIR_FEW_DEGREE,
    RCR_PAIR_MIN_DEGREE, RCR_PAIR_SHARE, RUSTFFT_VERSION, YUKAWA_M2L_COST_CONSTANTS,
    YUKAWA_M2L_COSTS_AVX2, YUKAWA_M2L_COSTS_AVX512, YUKAWA_M2L_COSTS_NEON, auto_batched_max_degree,
    auto_batched_min_columns, auto_m2l_mul_add, auto_plane_wave_min_degree,
    auto_yukawa_batched_max_degree, auto_yukawa_batched_min_columns, batched_block_targets,
    batched_row_cuts, batched_row_slices, diagonal_auto_in_range, diagonal_beats_plane_waves,
    diagonal_beats_rcr, diagonal_chunk_targets, diagonal_costs, diagonal_rule_classes,
    offset_class, rcr_by_pairs, rustfft_cpu_features, wave_level_choice, yukawa_m2l_costs,
    yukawa_wave_choice,
};
pub use super::pruning::{DEFAULT_PRUNING_THRESHOLD, pruned_levels, pruned_levels_by_spacing};

/// The deepest level of a Morton key, 16 (CONVENTIONS §3.12).
const DEEPEST: usize = DEEPEST_LEVEL as usize;

/// The maximum leaf width in wavelengths, c_leaf = 1: decision D11 of
/// docs/helmholtz/roadmap.md (spikes/census/SPIKE_REPORT.md §3), the largest c_leaf with no high-frequency leaf on any reference workload at
/// tolerances 10⁻⁶ and 10⁻⁸. The leaf rule's constant of the record and the tests; the builder's
/// c_leaf is [`DEFAULT_C_LEAF`] (4; Helmholtz CH4.3e).
pub const D11_C_LEAF: f64 = 1.0;

/// The leaf rule of proposal §3.7: the shallowest level l whose boxes are at most
/// c_leaf λ wide, w 2⁻ˡ ≤ c_leaf λ with w the side of `domain` and λ
/// ([`Wavenumber::wavelength`]) 2π / Re k, capped at level 16; 0 for Yukawa, which has
/// no rule.
///
/// The builder passes it to `tetraleaf_octree::OctreeOptions::with_min_leaf_level`, which
/// refines every box that holds a key and lies above it, so no leaf that holds a point is
/// wider than c_leaf λ, unless the octree's `max_level` lies above the level (it is 16 in
/// the FMM) or k w > 2¹⁶ · 2π c_leaf, where the cap leaves the leaves of level 16. Empty
/// leaves may be wider. Level 0, the octree option's default, adds no condition.
/// [`D11_C_LEAF`] is the value of D11.
///
/// # Panics
///
/// Unless `c_leaf` is positive and finite.
pub fn min_leaf_level(k: &Wavenumber, domain: &Domain, c_leaf: f64) -> usize {
    assert!(
        c_leaf > 0.0 && c_leaf.is_finite(),
        "c_leaf must be positive and finite, got {c_leaf}"
    );
    let Some(lambda) = k.wavelength() else {
        return 0;
    };
    let widest = c_leaf * lambda;
    (0..=DEEPEST)
        .find(|&l| domain.side() * 0.5f64.powi(l as i32) <= widest)
        .unwrap_or(DEEPEST)
}
