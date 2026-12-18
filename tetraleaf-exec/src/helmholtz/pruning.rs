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
//! The second clause (Helmholtz CH2.3g; review 2026-12-03, A15): the ratio above is 1 at the
//! coarsest occupied leaf level for every κ, so where κ w_leaf is large a far field that carries
//! nothing is computed (W3 at 10⁶, κD = 1000: the errors at P2P's floor at every ε). A target's
//! nearest sources lie about the points' spacing s away, so its field is at least about the kernel
//! at s, and level l is pruned also where
//!
//! ```text
//! e^{−κ (w_l − s)} · s / w_l ≤ θ_D ε,
//! ```
//!
//! on every level, the leaves' included ([`pruned_levels_by_spacing`]). s = w_c / n̄^{1/3} at most
//! w_c, with w_c the coarsest occupied leaf's width and n̄ the mean source points per occupied leaf
//! (a leaf holding a source), both over the whole tree (the builder all-reduces the counts), the
//! conservative reading: a deeper leaf never widens the clause. As s ≤ w_c and x e^{κx} grows with x,
//! the clause prunes every level the first does. A pruned level may then hold leaves: their P2M and
//! L2P are skipped (their expansions are read by nothing), their X sources' P2L and their M2L are
//! empty (separation at least w_l), and a leaf's M2P, whose W sources lie on the next level at least
//! w_{l+1} away, runs unless that level is pruned too (`HelmholtzOperator::skips`). The builder's
//! `HelmholtzTuning::pruning_spacing` turns the clause on (the default since Helmholtz group D, D-3:
//! within ε on CH2.3c's 1,128 cases and trees of 2 and 4 points per leaf but one, W1 with 2 points per
//! leaf at κD = 1000 and the constant density, whose miss is the same bits with the clause off and with
//! pruning off; the evaluation 0.78× at 10⁶, W3 at κD = 1000 and 10⁻⁸ 0.29×) or off.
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

/// The number n of pruned levels under both clauses (Helmholtz CH2.3g; module documentation): the
/// larger of [`pruned_levels`] and the count of the levels l < `nlevels` (the leaves' included) with
/// e^{−κ (w_l − s)} s / w_l ≤ θ_D ε, s = w_c / max(1, `mean_points`)^{1/3}, w_c the width of
/// `leaf_level` (the coarsest occupied leaf's) and `mean_points` the mean source points per occupied
/// leaf over the whole tree. 0 for real k. A function of k, the domain, ε, θ_D, the two levels and
/// the mean alone, so every rank given the agreed counts prunes the same levels (constraint 9).
///
/// # Panics
///
/// Unless 0 < ε < 1, θ_D is finite and positive, `mean_points` is finite and not negative, and
/// `leaf_level` < `nlevels`.
pub fn pruned_levels_by_spacing(
    k: &Wavenumber,
    domain: &Domain,
    epsilon: f64,
    theta: f64,
    leaf_level: usize,
    nlevels: usize,
    mean_points: f64,
) -> usize {
    let first = pruned_levels(k, domain, epsilon, theta, leaf_level);
    assert!(
        mean_points.is_finite() && mean_points >= 0.0,
        "the mean points per leaf must be finite and not negative, got {mean_points}"
    );
    assert!(
        leaf_level < nlevels,
        "the coarsest occupied leaf level {leaf_level} must lie below the {nlevels} levels"
    );
    if k.kind() == WavenumberKind::Real {
        return 0;
    }
    let kappa = k.im();
    let spacing = 2.0 * radius(leaf_level, domain) / mean_points.max(1.0).cbrt();
    let bound = theta * epsilon;
    let second = (0..nlevels)
        .rev()
        .find(|&l| {
            let width = 2.0 * radius(l, domain);
            (-kappa * (width - spacing)).exp() * spacing / width <= bound
        })
        .map_or(0, |l| l + 1);
    first.max(second)
}
