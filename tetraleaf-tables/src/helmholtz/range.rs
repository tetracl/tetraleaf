//! The f64 range of the RCR tables (Helmholtz CH2.3b; review 2026-11-19, M13).
//!
//! [`HelmholtzTables`](super::HelmholtzTables) forms every coefficient in f64, and two of its
//! parts leave f64's range on some levels and degrees:
//!
//! - **The translations.** M2M's and L2L's coefficients carry the power scales as one factor
//!   per entry, (s_c/s_P)ⁿ s_P^{n−n′} (the [module documentation](super), "The stored form,
//!   folded in"), with s_P = min(|k̂_l| √3, 1) the scale of the parent level l. With s_c ≤ s_P ≤ 1,
//!   (s_c/s_P)ⁿ ≤ 1 and s_P^{n−n′} ≤ s_P^{−q_l} for every source degree n ≥ 0 and target degree
//!   n′ ≤ q_l, so the factor is largest at (n, n′) = (0, q_l), M2M's into the parent's last
//!   degree and L2L's from it, where it is s_P^{−q_l}: finite while q_l log₁₀(1/s_P) ≲ 308, for
//!   example q_l ≤ 44 at the octree's deepest level 16 with κD = 10⁻². Beyond it the factor is
//!   infinite and the coefficient infinite or, against an (S|S) entry Ê of order
//!   (k̂ a_c)^{|n′ − n|} that underflowed, not a number, which the build's finiteness assert on
//!   every coefficient (since CH3.1a) refuses with a panic partway through the build. Where the
//!   factor is finite so is each coefficient: its large values meet |n′ − n| near q_l, where Ê
//!   is of order s_c^{q_l}.
//!   [`translations_in_range`] forms the factor at (0, q_l) exactly as the build does.
//! - **The M2L.** On a level whose coaxial M2L tables come from the recursion (Re(k̂) a ≤ 40,
//!   Yukawa always), the (S|R) start column s^l hₗ(k̂ t), l ≤ 2 q_l, and the entries the
//!   recursions form from it leave f64 near 2 q_l ≈ 175 at the nearest V offset (t = 4) when
//!   s < 1, further at s = 1 and under damping; `CoaxialTable::m2l` then panics.
//!   [`m2l_in_range`] asks `tetraleaf_math::coaxial::m2l_in_range` at the level's 15 distances
//!   with the build's arguments, which runs the build's own recursion and keeps nothing.
//!   The M2L's coefficient multiplies Ê by 4π ik̂ e^{2β − Im(k̂)|t|} (Yukawa 4πκ̂ e^{2β − κ̂|t|}),
//!   whose size is at most a few hundred on a recursion level; an Ê within that factor of
//!   f64's largest value, a window narrower than one degree's growth, is not refused here and
//!   would meet the build's finiteness assert.
//!
//! [`check`] refuses a tree's degrees before any table is built: the translations of every
//! level pair and the M2L of every level a caller names. It reads k̂₀, the degrees and the levels
//! alone (constraint 9 of the proposal's §2), so every rank that passes the same agreed inputs
//! refuses or none does. [`translation_limit`] and [`m2l_limit`] give the largest degree in range
//! below a refused one. f32 tables are the f64 tables rounded, and their range is not stated or
//! checked here (their M2L coefficients overflow f32 from q = 18 on level 2, silently, CH2.3b's
//! probe): CONVENTIONS §3.15 reserves f32 (D3), and CH7.1 states and refuses its ranges.

use tetraleaf_math::Complex;
use tetraleaf_math::coaxial;
use tetraleaf_ref::helmholtz::Level;
use thiserror::Error;

use super::power_ratio;
use crate::geometry::m2l_offsets;

/// Which part of a level's tables leaves f64's range.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RangeLimit {
    /// M2M and L2L between the level and its children: the power scales' factor
    /// s_P^{−q_l} overflows.
    Translations,
    /// The level's coaxial M2L tables: the (S|R) start column or an entry of the recursion
    /// overflows.
    M2l,
}

impl std::fmt::Display for RangeLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Translations => write!(f, "M2M and L2L to its children"),
            Self::M2l => write!(f, "M2L tables"),
        }
    }
}

/// A level whose tables would leave f64's range ([`check`]).
#[derive(Clone, Copy, Debug, Error, PartialEq, Eq)]
#[error(
    "level {level}'s {limit} leave f64's range at degree {degree} ({})",
    match max_degree {
        Some(max) => format!("the largest degree in range is {max}"),
        None => "no degree is in range".to_string(),
    }
)]
pub struct RangeError {
    /// The level (the parent's for [`RangeLimit::Translations`]).
    pub level: usize,
    /// Which tables.
    pub limit: RangeLimit,
    /// The level's M2L degree q_l, refused.
    pub degree: usize,
    /// The largest degree below it in range, `None` if none is.
    pub max_degree: Option<usize>,
}

/// Whether M2M and L2L between a parent level of degree `parent_degree` (q_l, its M2L degree)
/// and its children are within f64's range, `child_k_hat` the children's k̂_{l+1}
/// ([`HelmholtzTables::k_hat`](super::HelmholtzTables::k_hat)): the factor
/// (s_c/s_P)ⁿ s_P^{n−n′} at its largest entry, (0, q_l), finite, formed as the build forms it
/// (the [module documentation](self)). Always true at s_P = 1.
///
/// ```
/// use tetraleaf_math::Complex;
/// use tetraleaf_tables::helmholtz::range::translations_in_range;
///
/// // Yukawa, the children's κ̂ = 10⁻⁸: s_P = 2√3 · 10⁻⁸ ≈ 3.5 · 10⁻⁸, so q ≤ 41.
/// let k = Complex::new(0.0, 1e-8);
/// assert!(translations_in_range(k, 41));
/// assert!(!translations_in_range(k, 42));
/// ```
pub fn translations_in_range(child_k_hat: Complex<f64>, parent_degree: usize) -> bool {
    // The levels of `HelmholtzTables::build_by`'s M2M and L2L parts.
    let child = Level::new(child_k_hat, 1.0);
    let parent = Level::new(child_k_hat, 2.0);
    power_ratio(child.scale(), 0, parent.scale(), parent_degree).is_finite()
}

/// Whether a level's coaxial M2L tables at degree `degree` (q_l) are within f64's range,
/// `k_hat` the level's k̂_l ([`HelmholtzTables::k_hat`](super::HelmholtzTables::k_hat)):
/// `tetraleaf_math::coaxial::m2l_in_range` at each of the 15 distances |t| = 2|d| of the V
/// offsets, with the level's k̂, circumradius and power scale, as the build calls
/// `CoaxialTable::m2l`. O(q³) per distance where the recursion builds the tables.
///
/// ```
/// use tetraleaf_math::Complex;
/// use tetraleaf_tables::helmholtz::range::m2l_in_range;
///
/// let k = Complex::new(0.0, 0.01);
/// assert!(m2l_in_range(k, 24));
/// assert!(!m2l_in_range(k, 90));
/// ```
pub fn m2l_in_range(k_hat: Complex<f64>, degree: usize) -> bool {
    let level = Level::new(k_hat, 1.0);
    let (k, a, s) = (level.k(), level.circumradius(), level.scale());
    distances()
        .into_iter()
        .all(|t| coaxial::m2l_in_range(k, t, a, s, degree, degree))
}

/// The largest parent degree below `refused` with the translations in range
/// ([`translations_in_range`]), `None` if none is. The predicate is monotone in the degree.
pub fn translation_limit(child_k_hat: Complex<f64>, refused: usize) -> Option<usize> {
    largest_below(refused, |q| translations_in_range(child_k_hat, q))
}

/// The largest degree below `refused` with the level's M2L tables in range
/// ([`m2l_in_range`]), `None` if none is. The predicate is monotone in the degree (a table's
/// entries are a block of a larger degree's, `CoaxialTable`'s recursion).
pub fn m2l_limit(k_hat: Complex<f64>, refused: usize) -> Option<usize> {
    largest_below(refused, |q| m2l_in_range(k_hat, q))
}

/// Refuses the degrees of a tree before its tables are built: per level l from 0, the
/// translations between l and l + 1 at l's M2L degree q_l (every level but the finest), then
/// l's M2L tables where `m2l_levels[l]` (levels from 2). `k_root` is k̂₀ and `m2l_degrees` the
/// levels' q_l, as [`HelmholtzTables::build_by`](super::HelmholtzTables::build_by) takes them;
/// k̂_l = k̂₀ / 2^l as it forms them. The first level that leaves f64's range is the error.
///
/// # Panics
///
/// If `m2l_levels` does not have one entry per level.
pub fn check(
    k_root: Complex<f64>,
    m2l_degrees: &[usize],
    m2l_levels: &[bool],
) -> Result<(), RangeError> {
    let nlevels = m2l_degrees.len();
    assert_eq!(
        m2l_levels.len(),
        nlevels,
        "one entry per level in a level mask"
    );
    let k_hat = |l: usize| k_root * (0.5f64).powi(l as i32);
    for (l, &q) in m2l_degrees.iter().enumerate() {
        if l + 1 < nlevels && !translations_in_range(k_hat(l + 1), q) {
            return Err(RangeError {
                level: l,
                limit: RangeLimit::Translations,
                degree: q,
                max_degree: translation_limit(k_hat(l + 1), q),
            });
        }
        if l >= 2 && m2l_levels[l] && !m2l_in_range(k_hat(l), q) {
            return Err(RangeError {
                level: l,
                limit: RangeLimit::M2l,
                degree: q,
                max_degree: m2l_limit(k_hat(l), q),
            });
        }
    }
    Ok(())
}

/// The 15 distances |t| = 2√|d|² of the V offsets in level units, as the build forms them.
fn distances() -> Vec<f64> {
    let mut squared: Vec<i64> = m2l_offsets()
        .iter()
        .map(|d| d.iter().map(|x| x * x).sum())
        .collect();
    squared.sort_unstable();
    squared.dedup();
    squared.iter().map(|&d| 2.0 * (d as f64).sqrt()).collect()
}

/// The largest q < `refused` with `in_range(q)`, by bisection on a monotone predicate.
fn largest_below(refused: usize, in_range: impl Fn(usize) -> bool) -> Option<usize> {
    if refused == 0 || !in_range(0) {
        return None;
    }
    // in_range(lo), and nothing from hi on (by the caller's refusal and monotonicity).
    let (mut lo, mut hi) = (0, refused);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if in_range(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(lo)
}
