//! The pruning of the coarse levels of a decaying kernel, Yukawa's (Helmholtz CH2.3a) and complex
//! k's (Helmholtz CH5.1a; docs/design/helmholtz-fmm-proposal.md §5.5, "Pruning", §5.6 and §6.3).
//!
//! Level l is pruned when the largest kernel value its far-field lists can carry, relative to
//! the kernel at a leaf width, is below θ_D ε:
//!
//! ```text
//! e^{−κ (w_l − w_leaf)} · w_leaf / w_l ≤ θ_D ε,
//! ```
//!
//! with κ = Im k (Yukawa's κ for k = iκ; complex k's decay rate, proposal §5.6), w_l = 2 r_l
//! the width of level l's boxes in the units of k, ε the FMM's tolerance and θ_D the threshold of [`Pruning::Threshold`]. w_leaf is the width of the
//! coarsest level that holds an occupied leaf (a leaf with a source or a target point), over
//! the whole tree: proposal §5.5 says "the kernel at a leaf width", and the coarsest occupied
//! leaf is its conservative reading. A target in a leaf of width w has near sources as far as
//! about w, and its far field on a level at or above that leaf's is at least w_l away, so the
//! ratio is the kernel's at w_l over its at w; a deeper leaf's width would prune levels that hold
//! occupied leaves, whose targets' near field may be as small as their far field (a sparse
//! region). Only levels coarser than that leaf are candidates, so a pruned level holds no
//! occupied leaf.
//!
//! The ratio falls as w_l grows, so pruning a level prunes every coarser one: the pruned levels
//! are 0..n, n = [`pruned_levels`]. They depend on k, the domain, ε, θ_D and the tree's coarsest
//! occupied leaf level only (proposal §2, constraint 9), so every rank prunes the same levels.
//! Yukawa and complex k prune (complex k since Helmholtz CH5.1a: |e^{ikr}/r| = e^{−Im(k) r}/r, so
//! the ratio is Yukawa's at κ = Im k, and Re k changes nothing); real k does not decay. A pruned
//! level is the regime D of proposal §3.6 (`helmholtz::Regime`). On pruned levels the operator's
//! M2L, P2L and M2P calls are empty, the M2M calls into them and the L2L calls out of them are skipped, and their multipoles and
//! locals stay zero (`HelmholtzOperator::with_pruned_levels`); the plan is unchanged.
//!
//! θ_D is [`DEFAULT_PRUNING_THRESHOLD`] by default since Helmholtz CH2.3c, which calibrated it on
//! the FMM's errors (tetraleaf-validate/results/helmholtz-ch2-3c.md): [`Pruning::default`] is
//! `Threshold(DEFAULT_PRUNING_THRESHOLD)`, so Yukawa with a tolerance prunes by default, and so
//! does complex k since Helmholtz CH5.1a (at the same θ_D, calibrated on Yukawa; CH5.1a's report,
//! tetraleaf-validate/results/helmholtz-ch5-1a.md, measures it on complex k); real k and named
//! degrees prune nothing. [`Pruning::Off`] gives the FMM before CH2.3c on Yukawa and before CH5.1a
//! on complex k.
//!
//! ```
//! use tetraleaf_exec::geometry::Domain;
//! use tetraleaf_exec::helmholtz::Wavenumber;
//! use tetraleaf_exec::helmholtz::pruning::pruned_levels;
//! use tetraleaf_octree::PhysicalBox;
//!
//! let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
//! // κD = 100, leaves on level 4 (w = 1/16): level 2 (w = 1/4) gives e^{−18.75} / 4 ≈ 1.8e-9,
//! // level 3 (w = 1/8) e^{−6.25} / 2 ≈ 9.7e-4. At ε = 10⁻⁶ and θ_D = 1 levels 0, 1 and 2 go.
//! let k = Wavenumber::new(0.0, 100.0).unwrap();
//! assert_eq!(pruned_levels(&k, &domain, 1e-6, 1.0, 4), 3);
//! // Complex k decays by Im k alone: the same levels at κD = 100, whatever Re k.
//! let k = Wavenumber::new(30.0, 100.0).unwrap();
//! assert_eq!(pruned_levels(&k, &domain, 1e-6, 1.0, 4), 3);
//! // Real k does not decay: nothing is pruned.
//! let k = Wavenumber::new(100.0, 0.0).unwrap();
//! assert_eq!(pruned_levels(&k, &domain, 1e-6, 1.0, 4), 0);
//! ```

use thiserror::Error;

use super::{Wavenumber, WavenumberKind};
use crate::geometry::{Domain, radius};

/// θ_D of the default pruning (Helmholtz CH2.3c; module documentation): 0.01, a factor 10 below
/// the largest θ_D that passed CH2.3c's cases (0.1, which spent up to 0.083 ε of its 0.1 ε on the
/// constant density at κ w_leaf ≈ 1–2, where the rule's one-source estimate is least conservative).
pub const DEFAULT_PRUNING_THRESHOLD: f64 = 0.01;

/// Whether the FMM prunes the coarse levels of Yukawa and complex k (module documentation). The
/// default is `Threshold(DEFAULT_PRUNING_THRESHOLD)` since Helmholtz CH2.3c (`Off` before; complex
/// k pruned since Helmholtz CH5.1a).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pruning {
    /// No level pruned (the default until Helmholtz CH2.3c).
    Off,
    /// Levels pruned at the threshold θ_D, finite and positive.
    Threshold(f64),
}

impl Default for Pruning {
    /// `Threshold(DEFAULT_PRUNING_THRESHOLD)` (Helmholtz CH2.3c).
    fn default() -> Self {
        Self::Threshold(DEFAULT_PRUNING_THRESHOLD)
    }
}

/// Why a [`Pruning`] was refused.
#[derive(Clone, Copy, Debug, Error, PartialEq)]
pub enum PruningError {
    /// θ_D is not finite and positive.
    #[error("the pruning threshold θ_D must be finite and positive, got {0}")]
    Threshold(f64),
}

impl Pruning {
    /// Checks the threshold.
    ///
    /// # Errors
    ///
    /// [`PruningError::Threshold`] unless θ_D is finite and positive (NaN included).
    pub fn check(self) -> Result<(), PruningError> {
        match self {
            Self::Off => Ok(()),
            Self::Threshold(theta) if theta.is_finite() && theta > 0.0 => Ok(()),
            Self::Threshold(theta) => Err(PruningError::Threshold(theta)),
        }
    }
}

/// The number n of pruned levels, levels 0..n (module documentation): the levels l below
/// `leaf_level` with e^{−κ (w_l − w_leaf)} w_leaf / w_l ≤ θ_D ε, w_leaf the width of
/// `leaf_level`, the coarsest level holding an occupied leaf, and κ = Im k. 0 for real k (Im k = 0):
/// Yukawa and complex k prune (complex k since Helmholtz CH5.1a).
///
/// # Panics
///
/// Unless 0 < ε < 1 and θ_D is finite and positive.
pub fn pruned_levels(
    k: &Wavenumber,
    domain: &Domain,
    epsilon: f64,
    theta: f64,
    leaf_level: usize,
) -> usize {
    assert!(
        epsilon > 0.0 && epsilon < 1.0,
        "the tolerance must lie in (0, 1), got {epsilon}"
    );
    assert!(
        Pruning::Threshold(theta).check().is_ok(),
        "the pruning threshold must be finite and positive, got {theta}"
    );
    if k.kind() == WavenumberKind::Real {
        return 0;
    }
    let kappa = k.im();
    let leaf = 2.0 * radius(leaf_level, domain);
    let bound = theta * epsilon;
    // The ratio falls with w_l (coarser levels), so the pruned levels are the coarsest ones:
    // count down from the leaf level until a level keeps its far field.
    (0..leaf_level)
        .rev()
        .find(|&l| {
            let width = 2.0 * radius(l, domain);
            (-kappa * (width - leaf)).exp() * leaf / width <= bound
        })
        .map_or(0, |l| l + 1)
}
