//! The f64 range of the RCR tables (Helmholtz CH2.3b).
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
//! below a refused one.
//!
//! **f32** (Helmholtz CH7.7). f32 tables are the f64 tables rounded entry by entry, so a
//! coefficient finite in f64 may still leave f32's range: the M2L coefficients overflow f32 from
//! q = 18 on level 2 at k̂₂ = 10⁻⁶i, 0.01i and 0.3 (CH2.3b's probe), silently, as an infinity
//! after the rounding. [`check_for`] with [`Width::F32`] refuses them before the build: the f64
//! check first, then every stored coefficient of the parts it names formed in f64 as the build
//! forms it (the tables of [`translations_in_range_for`] and [`m2l_in_range_for`]) and each real
//! and imaginary part held to f32's largest finite value. The translations' check reads the
//! child level's M2L degree q_{l+1} for its P2M degree p_{l+1} ≤ q_{l+1}, a superset of the
//! build's entries, so it refuses no fewer; measured, the translations' f32 limit is f64's (their
//! coefficients stay of order one where the factor is large, Ê being of order s_c^{q_l} there),
//! and the M2L's is q = 17 at s < 1, 31 at k̂₂ = 3 + 0.5i (`tests/helmholtz/range.rs`). With [`Width::F64`] every function here is the f64
//! check above, unchanged. The stored coefficients' underflow below f32's smallest normal value is
//! not refused: the term a flushed coefficient carries is below f32's rounding of the sum
//! (CONVENTIONS §3.15, "Precision and range").

use tetraleaf_math::coaxial::{self, CoaxialTable};
use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_ref::helmholtz::{Level, rcr};
use thiserror::Error;

use super::{four_pi_ik, power_ratio};
use crate::geometry::m2l_offsets;
use crate::parts::{Parts, Serial};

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

/// The scalar whose range a check reads (Helmholtz CH7.7): the stored tables' type.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Width {
    /// f64: the build's own range.
    F64,
    /// f32: the f64 tables rounded to f32.
    F32,
}

impl Width {
    /// The width of `T`: f32 for a 4-byte scalar, else f64.
    pub fn of<T: RealScalar>() -> Self {
        if std::mem::size_of::<T>() == 4 {
            Self::F32
        } else {
            Self::F64
        }
    }

    /// The largest finite value of the width, in f64.
    pub fn largest(self) -> f64 {
        match self {
            Self::F64 => f64::MAX,
            Self::F32 => f64::from(f32::MAX),
        }
    }
}

impl std::fmt::Display for Width {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::F64 => write!(f, "f64"),
            Self::F32 => write!(f, "f32"),
        }
    }
}

/// A level whose tables would leave the stored width's range ([`check`], [`check_for`]).
#[derive(Clone, Copy, Debug, Error, PartialEq, Eq)]
#[error(
    "level {level}'s {limit} leave {width}'s range at degree {degree} ({})",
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
    /// The width whose range the tables leave (Helmholtz CH7.7).
    pub width: Width,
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
    // The levels of `HelmholtzTables::build`'s M2M and L2L parts.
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
/// levels' q_l, as [`HelmholtzTables::build`](super::HelmholtzTables::build) takes them;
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
    check_for(Width::F64, k_root, m2l_degrees, m2l_levels)
}

/// [`check`] for tables stored in `width` (Helmholtz CH7.7; the [module documentation](self),
/// "f32"): with [`Width::F64`] it is [`check`]; with [`Width::F32`] each level's translations
/// ([`translations_in_range_for`], the child's q_{l+1} its P2M degree) and M2L tables
/// ([`m2l_in_range_for`]) as stored in f32. The first level out of range is the error.
///
/// # Panics
///
/// If `m2l_levels` does not have one entry per level.
pub fn check_for(
    width: Width,
    k_root: Complex<f64>,
    m2l_degrees: &[usize],
    m2l_levels: &[bool],
) -> Result<(), RangeError> {
    let translation_levels = vec![true; m2l_degrees.len()];
    check_for_masked(
        width,
        k_root,
        m2l_degrees,
        &translation_levels,
        m2l_levels,
        &Serial,
    )
}

/// As [`check_for`], but checks translations only on levels where `translation_levels[l]` is
/// true and coaxial M2L tables only on levels where `m2l_levels[l]` is true, running the
/// `Width::F32` table checks in parallel across `parts`.
///
/// The returned error is deterministic and matches the sequential scan order: ascending level
/// index `l`, translations before M2L on the same level.
///
/// # Panics
///
/// If `translation_levels` or `m2l_levels` does not have one entry per level, or if `parts.map`
/// does not return one result per scheduled part.
pub fn check_for_masked(
    width: Width,
    k_root: Complex<f64>,
    m2l_degrees: &[usize],
    translation_levels: &[bool],
    m2l_levels: &[bool],
    parts: &impl Parts,
) -> Result<(), RangeError> {
    let nlevels = m2l_degrees.len();
    assert_eq!(
        translation_levels.len(),
        nlevels,
        "one entry per level in a translation level mask"
    );
    assert_eq!(
        m2l_levels.len(),
        nlevels,
        "one entry per level in a level mask"
    );
    let k_hat = |l: usize| k_root * (0.5f64).powi(l as i32);
    if width == Width::F64 {
        for (l, &q) in m2l_degrees.iter().enumerate() {
            if l + 1 < nlevels && translation_levels[l] {
                let child = m2l_degrees[l + 1];
                if !translations_in_range_for(width, k_hat(l + 1), q, child) {
                    return Err(RangeError {
                        level: l,
                        limit: RangeLimit::Translations,
                        degree: q,
                        max_degree: largest_below(q, |q| {
                            translations_in_range_for(width, k_hat(l + 1), q, child)
                        }),
                        width,
                    });
                }
            }
            if l >= 2 && m2l_levels[l] && !m2l_in_range_for(width, k_hat(l), q) {
                return Err(RangeError {
                    level: l,
                    limit: RangeLimit::M2l,
                    degree: q,
                    max_degree: largest_below(q, |q| m2l_in_range_for(width, k_hat(l), q)),
                    width,
                });
            }
        }
        return Ok(());
    }

    // For Width::F32, evaluate every active translation pair and every (level, distance) M2L
    // table check in parallel across `parts`, then report the first failing level in ascending
    // order (translations before M2L on the same level).
    let dists = distances();
    #[derive(Clone, Copy)]
    enum CheckTask {
        Translation {
            level: usize,
            q: usize,
            child: usize,
        },
        M2lDistance {
            level: usize,
            q: usize,
            dist_idx: usize,
        },
    }
    let mut tasks = Vec::new();
    for (l, &q) in m2l_degrees.iter().enumerate() {
        if l + 1 < nlevels && translation_levels[l] {
            tasks.push(CheckTask::Translation {
                level: l,
                q,
                child: m2l_degrees[l + 1],
            });
        }
        if l >= 2 && m2l_levels[l] {
            for dist_idx in 0..dists.len() {
                tasks.push(CheckTask::M2lDistance {
                    level: l,
                    q,
                    dist_idx,
                });
            }
        }
    }
    let ok = parts.map(tasks.len(), &|i| match tasks[i] {
        CheckTask::Translation { level, q, child } => {
            translations_in_range_for(width, k_hat(level + 1), q, child)
        }
        CheckTask::M2lDistance { level, q, dist_idx } => {
            m2l_distance_in_range_f32(k_hat(level), dists[dist_idx], q)
        }
    });
    assert_eq!(ok.len(), tasks.len(), "the map gives one result per part");
    for (task, passed) in tasks.into_iter().zip(ok) {
        if !passed {
            return match task {
                CheckTask::Translation { level, q, child } => Err(RangeError {
                    level,
                    limit: RangeLimit::Translations,
                    degree: q,
                    max_degree: largest_below(q, |q| {
                        translations_in_range_for(width, k_hat(level + 1), q, child)
                    }),
                    width,
                }),
                CheckTask::M2lDistance { level, q, .. } => Err(RangeError {
                    level,
                    limit: RangeLimit::M2l,
                    degree: q,
                    max_degree: largest_below(q, |q| {
                        m2l_in_range_for_on(width, k_hat(level), q, parts)
                    }),
                    width,
                }),
            };
        }
    }
    Ok(())
}

/// [`translations_in_range`] for tables stored in `width` (Helmholtz CH7.7): with
/// [`Width::F32`] also every M2M and L2L coefficient between the parent of degree
/// `parent_degree` (q_l) and its children of degree `child_degree`, formed in f64 as
/// `HelmholtzTables::build` forms it (Ê of `rcr::m2m_table` and `rcr::l2l_table` times the power
/// scales' factor, L2L's ½), with each real and imaginary part at most f32's largest finite
/// value. Monotone in each degree (a larger degree's coefficients hold a smaller's).
pub fn translations_in_range_for(
    width: Width,
    child_k_hat: Complex<f64>,
    parent_degree: usize,
    child_degree: usize,
) -> bool {
    if !translations_in_range(child_k_hat, parent_degree) {
        return false;
    }
    if width == Width::F64 {
        return true;
    }
    let largest = width.largest();
    let child = Level::new(child_k_hat, 1.0);
    let parent = Level::new(child_k_hat, 2.0);
    let (sc, sp) = (child.scale(), parent.scale());
    let (q, p) = (parent_degree, child_degree);
    // `rcr::l2l_table(q, p, &child)` is `rcr::m2m_table(p, q, &child).reversed()` (same entry
    // magnitudes up to sign), scaled by 0.5 * power_ratio, so checking M2M alone covers both M2M
    // and L2L without building the table twice.
    let m2m = rcr::m2m_table(p, q, &child);
    let part = |e: Complex<f64>, factor: f64| e.re.abs().max(e.im.abs()) * factor;
    for m in 0..=p.min(q) {
        for n_parent in m..=q {
            for n_child in m..=p {
                let up = part(
                    m2m.get(m, n_parent, n_child),
                    power_ratio(sc, n_child, sp, n_parent),
                );
                if up.is_nan() || up > largest {
                    return false;
                }
            }
        }
    }
    true
}

/// [`m2l_in_range`] for tables stored in `width` (Helmholtz CH7.7): with [`Width::F32`] also
/// every coefficient of the level's coaxial M2L tables at the 15 distances, Ê of
/// `CoaxialTable::m2l` times 4π ik̂ e^{2β − Im(k̂)|t|} (Yukawa: 4πκ̂ e^{2β − κ̂|t|} on a real or
/// imaginary part of Ê) as `HelmholtzTables::build` forms it, with each real and imaginary part
/// at most f32's largest finite value; on every level, also where the tables do not come from the
/// recursion. Monotone in the degree.
pub fn m2l_in_range_for(width: Width, k_hat: Complex<f64>, degree: usize) -> bool {
    m2l_in_range_for_on(width, k_hat, degree, &Serial)
}

/// As [`m2l_in_range_for`], running the 15 distance checks for [`Width::F32`] in parallel across
/// `parts`.
///
/// # Panics
///
/// If `parts.map` does not return one result per distance.
pub fn m2l_in_range_for_on(
    width: Width,
    k_hat: Complex<f64>,
    degree: usize,
    parts: &impl Parts,
) -> bool {
    if width == Width::F64 {
        return m2l_in_range(k_hat, degree);
    }
    let dists = distances();
    let ok = parts.map(dists.len(), &|i| {
        m2l_distance_in_range_f32(k_hat, dists[i], degree)
    });
    assert_eq!(ok.len(), dists.len(), "the map gives one result per part");
    ok.into_iter().all(|ok| ok)
}

/// Whether one coaxial M2L table at distance `t` fits in `f32` (and `f64`).
fn m2l_distance_in_range_f32(k_hat: Complex<f64>, t: f64, degree: usize) -> bool {
    let level = Level::new(k_hat, 1.0);
    let (k, a, s, beta) = (
        level.k(),
        level.circumradius(),
        level.scale(),
        level.damping(),
    );
    if !coaxial::m2l_in_range(k, t, a, s, degree, degree) {
        return false;
    }
    let largest = Width::F32.largest();
    let yukawa = k.re == 0.0;
    let q = degree;
    let table = CoaxialTable::m2l(k, t, a, s, q, q);
    let damping = (beta + beta - k.im * t).exp();
    let factor = four_pi_ik(k) * damping;
    let kappa_factor = 4.0 * core::f64::consts::PI * k.im * damping;
    (0..=q).all(|m| {
        (m..=q).all(|n_out| {
            (m..=q).all(|n_in| {
                let e = table.get(m, n_out, n_in);
                let value = if yukawa {
                    e.re.abs().max(e.im.abs()) * kappa_factor.abs()
                } else {
                    let c = e * factor;
                    c.re.abs().max(c.im.abs())
                };
                !value.is_nan() && value <= largest
            })
        })
    })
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
