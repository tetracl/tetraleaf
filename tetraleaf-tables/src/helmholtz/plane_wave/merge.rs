//! Merge and shift of the Helmholtz exponential M2L (Helmholtz CH6.1d; CONVENTIONS §3.14,
//! "Merge and shift", with the conversions and shifts of §3.15, "Exponential M2L"): per
//! level the [`PlaneWaveLevel`] of a quadrature and the shift factors of the merge, and the
//! choice of a level's quadrature from its degree.
//!
//! # The shifts
//!
//! A V pair from slot a (one of the 216 children of a parent's colleagues) to child b of
//! the parent has the offset b + 2 − a box widths, translated along its direction
//! ([`MergeGeometry`], §3.14). Merge and shift factors its shift as slot → parent, then
//! parent → child (shifts compose: T(d₁) T(d₂) = T(d₁ + d₂)):
//!
//! - the **source shift** of a slot, d = (5 − 2a)/2 per axis, rotated into the direction's
//!   frame; the slots of the six directions share one factor table per distinct (rotated
//!   d, up or down), as Laplace's tables do ([`source_shift`](MergeLevel::source_shift));
//! - the **child shift** of a direction and child, d = (2b − 1)/2 per axis, rotated
//!   ([`child_shift`](MergeLevel::child_shift)).
//!
//! Each table is [`PlaneWaveLevel::shift_factors`]' 2W reals, formed in f64 and rounded to
//! T. The product of a slot's and a child's shift is the pair's to rounding
//! (`tests/helmholtz/plane_wave_merge.rs`).
//!
//! # The build in parts
//!
//! A level's tables are its quadrature (the α and Fourier counts of each node, three Bessel
//! tails each: about 55–60 % of a level's serial build), its [`PlaneWaveLevel`] (each
//! node's cos and sin of mαⱼ and factors Pₖ(n, m), and the two frames' rotation blocks)
//! and its 152 shift tables (104 distinct source shifts and 48 child shifts, W complex
//! exponentials each: about 40 %). [`PlaneWaveM2l::build`] builds them in
//! three maps of a caller's [`Parts`], every level's parts in one map (Helmholtz CH4.0j;
//! one part per level since CH4.0h): every node's counts; every node's values and every
//! frame's blocks; every shift table. Each part is the serial build's function of the
//! level's inputs and its number alone, and the results are put together in part order (the
//! shift tables kept as computed, one allocation each), so the tables are the serial
//! build's bit for bit on any map; [`MergeLevel::new`] is the same build on [`Serial`].
//!
//! [`PlaneWaveM2l::build`] with a store (Helmholtz CH2.2b3a) takes each level from a
//! [`TableStore`] where it holds it, keyed by (k̂_l, p_l, the precision, the reach) (the store's
//! module documentation, "Keys"), and builds the others alone: a level's parts are functions of
//! its own inputs, so the tables are those built without it bit for bit. The levels are held by
//! [`Arc`], shared with the store; [`PlaneWaveM2l::build_report`] says per level what was built
//! or reused, the parts' thread-seconds and the bytes.
//!
//! # The quadrature of a level
//!
//! Measured in the FMM (Helmholtz CH6.1e, `tetraleaf-validate/results/helmholtz-ch6-1e.md`): on
//! CH3.1c's cases at the calibrated degrees, each level with a quadrature forced to each
//! precision alone, the FMM's relative ℓ2 errors of φ and ∇φ against the direct sum over
//! Rotation's. At the level's own degree the precision a level needs follows the FMM's
//! tolerance ε, not its degree or κ_l: iprec 2 stays within 1.05× Rotation's on every level
//! and case for 10⁻⁶ ≤ ε ≤ 10⁻³ ([`PLANE_WAVE_MIN_TOLERANCE`]) and misses it from ε = 10⁻⁷
//! (up to 5.4× there, 77× at 10⁻⁸); iprec 1 misses it from ε = 10⁻³ (up to 1.15× on one
//! level alone, 3.6× at 10⁻⁴); iprec 3 holds on most levels at 10⁻⁷ and 10⁻⁸ but not on
//! the deep levels of the clustered trees (κ_l ≤ 0.08: 1.12× at 10⁻⁷, 1.76× at 10⁻⁸ on one
//! level alone), where its degree-p waves err on the truncated multipole's tail (CH6.1c's
//! degree study).
//!
//! Below 10⁻⁶ the level's degree is raised (Helmholtz CH6.1f, the resolving degree,
//! `tetraleaf-validate/results/helmholtz-ch6-1f.md` §3). On the pair chain
//! FMM3D's tables fail only on the plateau's degrees (p = 20 at 10⁻⁷, 24 at 10⁻⁸), whose
//! multipoles' tails their waves do not resolve, and hold from a raised degree. iprec 2's
//! own error, though (its stated error reaches 10⁻⁷), lies above Rotation's on the FMM's
//! trees at 10⁻⁷ whatever the degree (Helmholtz CH6.1g: 1.25–6.6× on the tests' trees at
//! degrees 24 and 32, where the pair chain's worst-case charges hid it), so the band below
//! 10⁻⁶ takes iprec 3 at a degree that
//! resolves its tail on the pair chain (p + 8: 0.02–0.93× RCR's error at 10⁻⁷, 0.01–0.17× at
//! 10⁻⁸). A level with a quadrature runs at p_w = max(p_l, d) ([`plane_wave_degree`], d the
//! [`resolving_degree`]):
//!
//! | ε | precision | d |
//! | --- | --- | ---: |
//! | ε ≥ [`PLANE_WAVE_MIN_TOLERANCE`] (10⁻⁶) | iprec 2 | – (p_l) |
//! | [`RESOLVING_STEP_TOLERANCE`] (10⁻⁷) ≤ ε < 10⁻⁶ | iprec 3 | [`RESOLVING_DEGREE`] (28) |
//! | [`RESOLVING_MIN_TOLERANCE`] (10⁻⁸) ≤ ε < 10⁻⁷ | iprec 3 | [`RESOLVING_DEGREE_TIGHT`] (32) |
//! | ε < 10⁻⁸ | none (Rotation) | – |
//!
//! [`precision_for_tolerance`] gives the precision and [`resolving_degree`] gives d.
//! The FMM stores the level's expansions and runs M2L at p_w. `PlaneWaveRaise` controls
//! which other operators use p_w. The default rule also raises the leaf operators for
//! 10⁻⁸ ≤ ε < 10⁻⁷ (Helmholtz CH6.1g and CH6.1h, `tetraleaf-validate/results/helmholtz-ch6-1g.md`
//! and `tetraleaf-validate/results/helmholtz-ch6-1h.md`).
//!
//! An FMM with named degrees has no tolerance. [`precision_for_degree`] then takes the
//! tolerance a degree p meets on the low-frequency plateau of the calibrated degree rule
//! (`tetraleaf_exec::helmholtz::DegreeRule::CALIBRATED`, ⌈0.30 L² + 0.25 L + 2.60⌉ with
//! L = log₁₀(1/ε)): iprec 2 to [`MAX_PLANE_WAVE_DEGREE`], the plateau at
//! [`PLANE_WAVE_MIN_TOLERANCE`], none above, and never a raised degree. A high-frequency
//! level has a larger degree at the same ε, so it may get none where the tolerance would
//! give it iprec 2.
//!
//! [`select`] applies either on every level with a V list whose κ_l = k w_l lies in the
//! tables. Both are functions of k, the level's width, its degree and ε only (proposal §2,
//! constraint 9), so every rank chooses alike.

use std::sync::Arc;
use std::time::{Duration, Instant};

use tetraleaf_math::{Complex, RealScalar};

use super::super::bits;
use super::super::shared::SharedValues;
use super::super::store::{LevelBuild, PartKey, Stored, TableBuild, TableStore};
use super::pair::{LevelLayout, PlaneWaveLevel, owned};
use super::quadrature::{Precision, Quadrature, QuadratureNodes, RHO_MAX, assert_reach, domain_of};
use crate::parts::{Parts, Serial};
use crate::plane_wave::geometry::{self, CHILDREN, Direction, MergeGeometry, SLOTS};

/// The smallest tolerance at which a level with a quadrature runs at its own degree
/// (Helmholtz CH6.1e; the [module documentation](self)); below it [`resolving_degree`]
/// sets a degree floor. Under `HelmholtzM2l::Auto` it applies to levels selected for
/// waves throughout 10⁻⁸ ≤ ε < 10⁻⁶ (Helmholtz CH6.1h).
pub const PLANE_WAVE_MIN_TOLERANCE: f64 = 1e-6;

/// The tolerance below which the [`resolving_degree`] is [`RESOLVING_DEGREE_TIGHT`]
/// (Helmholtz CH6.1g).
pub const RESOLVING_STEP_TOLERANCE: f64 = 1e-7;

/// The smallest tolerance at which [`precision_for_tolerance`] gives a precision (Helmholtz
/// CH6.1f); Rotation below.
pub const RESOLVING_MIN_TOLERANCE: f64 = 1e-8;

/// The resolving degree for [`RESOLVING_STEP_TOLERANCE`] ≤ ε < [`PLANE_WAVE_MIN_TOLERANCE`]
/// (Helmholtz CH6.1g).
pub const RESOLVING_DEGREE: usize = 28;

/// The resolving degree for [`RESOLVING_MIN_TOLERANCE`] ≤ ε < [`RESOLVING_STEP_TOLERANCE`]
/// (Helmholtz CH6.1f).
pub const RESOLVING_DEGREE_TIGHT: usize = 32;

/// The largest degree [`precision_for_degree`] gives a precision: the calibrated plateau
/// at [`PLANE_WAVE_MIN_TOLERANCE`].
pub const MAX_PLANE_WAVE_DEGREE: usize = 15;

/// The precision the rule takes at ε ≥ [`PLANE_WAVE_MIN_TOLERANCE`], iprec 2 (the [module
/// documentation](self)); iprec 3 below.
pub const RULE_PRECISION: Precision = Precision::Iprec2;

/// The precision of the levels of an FMM at tolerance ε (the [module
/// documentation](self)): [`RULE_PRECISION`] for ε ≥ [`PLANE_WAVE_MIN_TOLERANCE`], iprec 3
/// for [`RESOLVING_MIN_TOLERANCE`] ≤ ε < [`PLANE_WAVE_MIN_TOLERANCE`], `None` below
/// (Rotation there) and for a ε that is not positive and finite. Below
/// [`PLANE_WAVE_MIN_TOLERANCE`] the precision holds at the [`resolving_degree`] only.
pub fn precision_for_tolerance(epsilon: f64) -> Option<Precision> {
    if !epsilon.is_finite() || epsilon < RESOLVING_MIN_TOLERANCE {
        None
    } else if epsilon < PLANE_WAVE_MIN_TOLERANCE {
        Some(Precision::Iprec3)
    } else {
        Some(RULE_PRECISION)
    }
}

/// The resolving degree d of the levels with a quadrature at tolerance ε (Helmholtz CH6.1f
/// and CH6.1g; the [module documentation](self)): 0 (the level's own degree) for
/// ε ≥ [`PLANE_WAVE_MIN_TOLERANCE`], [`RESOLVING_DEGREE`] for
/// [`RESOLVING_STEP_TOLERANCE`] ≤ ε < [`PLANE_WAVE_MIN_TOLERANCE`],
/// [`RESOLVING_DEGREE_TIGHT`] for [`RESOLVING_MIN_TOLERANCE`] ≤ ε <
/// [`RESOLVING_STEP_TOLERANCE`], and 0 where [`precision_for_tolerance`] gives none.
pub fn resolving_degree(epsilon: f64) -> usize {
    match precision_for_tolerance(epsilon) {
        None => 0,
        Some(_) if epsilon >= PLANE_WAVE_MIN_TOLERANCE => 0,
        Some(_) if epsilon >= RESOLVING_STEP_TOLERANCE => RESOLVING_DEGREE,
        Some(_) => RESOLVING_DEGREE_TIGHT,
    }
}

/// The degree p_w = max(p, d) at which a level of degree `p` with a quadrature runs at the
/// FMM's tolerance ε, d the [`resolving_degree`] (Helmholtz CH6.1g): p itself for
/// ε ≥ [`PLANE_WAVE_MIN_TOLERANCE`], never below p.
pub fn plane_wave_degree(p: usize, epsilon: f64) -> usize {
    p.max(resolving_degree(epsilon))
}

/// The precision of a level of named degree `p`, without a tolerance (the [module
/// documentation](self)): [`RULE_PRECISION`] to [`MAX_PLANE_WAVE_DEGREE`], `None` above
/// (Rotation there).
pub fn precision_for_degree(p: usize) -> Option<Precision> {
    (p <= MAX_PLANE_WAVE_DEGREE).then_some(RULE_PRECISION)
}

/// The precision of each level of a tree with k̂₀ = k r₀ at the root and degrees p_l, at
/// the FMM's tolerance if it has one: [`precision_for_tolerance`] of `tolerance` (which
/// below [`PLANE_WAVE_MIN_TOLERANCE`] holds at [`plane_wave_degree`] only), or
/// without one [`precision_for_degree`] of p_l, on the levels l ≥ 2 whose
/// κ_l = 2 k̂₀ 2⁻ˡ lies in the tables ([`domain_of`]), `None` on levels 0 and 1 (no V list)
/// and on the others. `None` everywhere unless k̂₀ is finite with Re k̂₀ > 0 and Im k̂₀ ≥ 0,
/// or is Yukawa's iκ̂₀ with κ̂₀ > 0 (Helmholtz CH2.1d2).
pub fn select(
    k_root: Complex<f64>,
    degrees: &[usize],
    tolerance: Option<f64>,
) -> Vec<Option<Precision>> {
    // Real and complex k, and Yukawa's k = iκ (Helmholtz CH2.1d2, `pair`'s "Yukawa").
    let valid = k_root.re.is_finite()
        && k_root.im.is_finite()
        && ((k_root.re > 0.0 && k_root.im >= 0.0) || (k_root.re == 0.0 && k_root.im > 0.0));
    degrees
        .iter()
        .enumerate()
        .map(|(l, &p)| {
            let kappa = level_k_hat(k_root, l) * 2.0;
            (valid && l >= 2 && domain_of(kappa).is_some())
                .then(|| match tolerance {
                    Some(epsilon) => precision_for_tolerance(epsilon),
                    None => precision_for_degree(p),
                })
                .flatten()
        })
        .collect()
}

/// k̂_l = k̂₀ 2⁻ˡ, as `HelmholtzTables` forms it.
fn level_k_hat(k_root: Complex<f64>, level: usize) -> Complex<f64> {
    k_root * (0.5f64).powi(level as i32)
}

/// A level's shift tables, each its 2W reals in an allocation of its own, so that a build
/// in parts keeps each part's table as computed (Helmholtz CH4.0j). Its `Debug` lists every
/// table's values in order, as one `Vec` of them all.
#[derive(Clone)]
struct Shifts<T: 'static>(Vec<SharedValues<T>>);

impl<T> Shifts<T> {
    /// The reals of every table.
    fn values(&self) -> usize {
        self.0.iter().map(|v| v.len()).sum()
    }
}

impl<T: core::fmt::Debug> core::fmt::Debug for Shifts<T> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_list()
            .entries(self.0.iter().flat_map(|v| v.iter()))
            .finish()
    }
}

/// One level's exponential M2L by merge and shift: its precision, its [`PlaneWaveLevel`]
/// and the merge's shift factors (the [module documentation](self)).
#[derive(Clone, Debug)]
pub struct MergeLevel<T: RealScalar> {
    precision: Precision,
    tables: PlaneWaveLevel<T>,
    /// The distinct source shifts, 2W reals each.
    source_shifts: Shifts<T>,
    /// Per direction and slot, the index of its source shift, or `u16::MAX`.
    source_index: Vec<[u16; SLOTS]>,
    /// Per direction and child, its child shift, 2W reals each.
    child_shifts: Shifts<T>,
}

impl<T: RealScalar> MergeLevel<T> {
    /// The level with k̂ = k r_l at degree p with the quadrature of κ = 2k̂ at `precision`,
    /// or `None` where κ lies outside the tables. Builds in f64 and rounds to T; allocates.
    ///
    /// # Panics
    ///
    /// As [`PlaneWaveLevel::new`] where κ lies in the tables but Re k̂ = 0 (a κ with a
    /// negative or non-finite part has no domain, so `None`).
    pub fn new(
        k_hat: Complex<f64>,
        p: usize,
        precision: Precision,
        geometry: &MergeGeometry,
    ) -> Option<Self> {
        Self::with_reach(k_hat, p, precision, geometry, RHO_MAX)
    }

    /// The level of [`new`](Self::new) with the α counts of
    /// [`Quadrature::with_reach`] for the lateral reach `reach` (Helmholtz CH6.2e);
    /// `with_reach(…, RHO_MAX)` is `new` bit for bit.
    ///
    /// # Panics
    ///
    /// As [`new`](Self::new), and as [`Quadrature::with_reach`] for a reach that is not
    /// finite or not above the source's reach.
    pub fn with_reach(
        k_hat: Complex<f64>,
        p: usize,
        precision: Precision,
        geometry: &MergeGeometry,
        reach: f64,
    ) -> Option<Self> {
        build_levels(
            &[Some((k_hat, p, precision))],
            &[],
            false,
            geometry,
            reach,
            &Serial,
        )
        .pop()
        .flatten()
        .map(|(level, _)| level)
    }

    /// The precision of its quadrature.
    pub fn precision(&self) -> Precision {
        self.precision
    }

    /// The level's conversions and pair translation.
    pub fn tables(&self) -> &PlaneWaveLevel<T> {
        &self.tables
    }

    /// The source shift of `slot` in `direction` (2W reals), or `None` if no pair of the
    /// slot has that direction.
    pub fn source_shift(&self, direction: Direction, slot: usize) -> Option<&[T]> {
        let index = self.source_index[direction.index()][slot];
        (index != u16::MAX).then(|| &self.source_shifts.0[index as usize][..])
    }

    /// The distinct source shifts.
    pub fn source_shift_count(&self) -> usize {
        self.source_shifts.0.len()
    }

    /// The index among the distinct source shifts of `slot`'s in `direction`, or `None` as
    /// [`source_shift`](Self::source_shift) (Helmholtz CH7.5d1, for a device).
    pub fn source_shift_index(&self, direction: Direction, slot: usize) -> Option<usize> {
        let index = self.source_index[direction.index()][slot];
        (index != u16::MAX).then_some(index as usize)
    }

    /// Distinct source shift `index` (2W reals), `index` below
    /// [`source_shift_count`](Self::source_shift_count).
    ///
    /// # Panics
    ///
    /// If `index` is out of range.
    pub fn source_shift_at(&self, index: usize) -> &[T] {
        &self.source_shifts.0[index]
    }

    /// The child shift of `child` in `direction` (2W reals).
    pub fn child_shift(&self, direction: Direction, child: usize) -> &[T] {
        &self.child_shifts.0[direction.index() * CHILDREN + child]
    }

    /// The bytes of its tables and shifts.
    pub fn bytes(&self) -> usize {
        self.tables.bytes()
            + (self.source_shifts.values() + self.child_shifts.values()) * size_of::<T>()
            + self.source_index.len() * size_of::<[u16; SLOTS]>()
    }
}

/// The exponential M2L of a tree's levels: a [`MergeLevel`] on each level with a precision,
/// and the merge's geometry. Its `Debug` text lists the levels and the geometry, not the build's
/// report, whose times differ from build to build.
#[derive(Clone)]
pub struct PlaneWaveM2l<T: RealScalar> {
    levels: Vec<Option<Arc<MergeLevel<T>>>>,
    geometry: MergeGeometry,
    /// Per level the build's share (Helmholtz CH2.2b3a).
    report: TableBuild,
    /// Per level whether the build took its caller's counted quadrature (Helmholtz CH4.7b2c).
    handed: Vec<bool>,
}

impl<T: RealScalar + core::fmt::Debug> core::fmt::Debug for PlaneWaveM2l<T> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("PlaneWaveM2l")
            .field("levels", &self.levels)
            .field("geometry", &self.geometry)
            .finish()
    }
}

/// Numerical parts of the selected levels in level order (CONVENTIONS §3.15).
/// The leader lends slices. All ranks receive the same ranges in typed windows.
/// Only the block counts and the geometry are local indexing data.
#[doc(hidden)]
pub struct WaveParts<N, A, V> {
    /// Full angular count and retained order count for each node.
    pub counts: Vec<usize>,
    /// λ and t.
    pub nodes: Vec<N>,
    /// Cosine and sine of each angle.
    pub angles: Vec<A>,
    /// Trigonometric, conversion, rotation and shift tables.
    pub values: Vec<V>,
}

impl<T: RealScalar> PlaneWaveM2l<T> {
    /// Borrow each numerical part without packing a second copy on the leader.
    #[doc(hidden)]
    pub fn parts(&self) -> WaveParts<&[Complex<f64>], &[f64], &[T]> {
        let mut parts = WaveParts {
            counts: vec![],
            nodes: vec![],
            angles: vec![],
            values: vec![],
        };
        for level in self.levels.iter().flatten() {
            let t = &level.tables;
            parts
                .counts
                .extend(t.blocks().iter().flat_map(|b| [b.full, b.orders]));
            parts.nodes.extend(t.node_values());
            parts.angles.extend(t.angles());
            let (or, oi) = t.outgoing_factors();
            let (ir, ii) = t.incoming_factors();
            parts.values.extend([
                t.cos_table(),
                t.sin_table(),
                or,
                oi,
                ir,
                ii,
                t.frame_blocks(1),
                t.frame_blocks(2),
            ]);
            for shifts in [&level.source_shifts, &level.child_shifts] {
                parts.values.extend(shifts.0.iter().map(|v| &v[..]));
            }
        }
        parts
    }

    /// Recreate the local indices over the leader's shared parts. Only the
    /// leader reports construction, store hits, and level bytes in [`TableBuild`]
    /// (non-leaders report zeros, matching the other per-node table families);
    /// [`PlaneWaveM2l::bytes`] reports logical bytes on every rank.
    ///
    /// # Panics
    /// If the parts do not have the layout of the selected levels.
    #[doc(hidden)]
    pub fn from_shared(
        k_root: Complex<f64>,
        degrees: &[usize],
        precisions: &[Option<Precision>],
        halved: bool,
        leader: Option<Self>,
        parts: WaveParts<SharedValues<Complex<f64>>, SharedValues<f64>, SharedValues<T>>,
    ) -> Self {
        let geometry = MergeGeometry::new();
        let offsets = ShiftOffsets::new(&geometry);
        assert_eq!(precisions.len(), degrees.len(), "one precision per level");
        assert!(
            precisions.iter().take(2).all(Option::is_none),
            "no V list on levels 0 and 1"
        );
        let mut counts = parts.counts.into_iter();
        let mut nodes = parts.nodes.into_iter();
        let mut angles = parts.angles.into_iter();
        let mut values = parts.values.into_iter();
        let (report, handed) = leader.map_or_else(
            || {
                (
                    TableBuild {
                        levels: vec![LevelBuild::default(); degrees.len()],
                        store_bytes: None,
                    },
                    vec![false; degrees.len()],
                )
            },
            |built| (built.report, built.handed),
        );
        let levels = precisions
            .iter()
            .enumerate()
            .map(|(l, &precision)| {
                let precision = precision?;
                let k = level_k_hat(k_root, l);
                // Recover the block offsets without repeating the Bessel counts.
                let q = QuadratureNodes::new(k * 2., precision, RHO_MAX)?;
                let sizes = (0..q.len())
                    .map(|_| (counts.next().unwrap(), counts.next().unwrap() - 1))
                    .collect();
                let q = q.with_counts(sizes);
                let layout = LevelLayout::of_quadrature(k, degrees[l], &q, halved);
                let tables = layout.assemble(
                    std::array::from_fn(|_| nodes.next().unwrap()),
                    std::array::from_fn(|_| angles.next().unwrap()),
                    std::array::from_fn(|_| values.next().unwrap()),
                    std::array::from_fn(|_| values.next().unwrap()),
                );
                let mut shifts = |n| {
                    Shifts(
                        (0..n)
                            .map(|_| {
                                let part = values.next().unwrap();
                                assert_eq!(part.len(), tables.wave_len());
                                part
                            })
                            .collect(),
                    )
                };
                let level = MergeLevel {
                    precision,
                    source_shifts: shifts(offsets.sources.len()),
                    child_shifts: shifts(offsets.children.len()),
                    source_index: offsets.source_index.clone(),
                    tables,
                };
                Some(Arc::new(level))
            })
            .collect();
        assert_eq!(counts.len() + nodes.len() + angles.len() + values.len(), 0);
        Self {
            levels,
            geometry,
            report,
            handed,
        }
    }

    /// The levels of a tree with k̂₀ = k r₀ and degrees p_l, level l with the quadrature of
    /// `precisions[l]` where it is `Some` and κ_l lies in the tables, none elsewhere
    /// ([`select`] gives the rule's precisions), every level's α counts for the lateral reach
    /// `reach` ([`Quadrature::with_reach`]; Helmholtz CH6.2e; [`RHO_MAX`] the FMM's). Builds in
    /// f64, in parts of `parts`: the same tables bit for bit on any map. Each level's quadrature
    /// counts by node, its [`PlaneWaveLevel`] and its shift tables one by one, every level's
    /// together (Helmholtz CH4.0j): the module documentation,
    /// "The build in parts". Allocates.
    ///
    /// With a `store`, each level is taken from it where it holds it and put into it where built
    /// (Helmholtz CH2.2b3a; module documentation, "The build in parts"), held by [`Arc`] with the
    /// store: the tables built without it bit for bit. One call is one build of the store's
    /// least-recently-used order, or part of an open store build
    /// ([`TableStore::begin_build`](crate::helmholtz::store::TableStore::begin_build), Helmholtz
    /// CH2.2c).
    ///
    /// `counted` is empty, or holds per level a quadrature its caller has already counted
    /// ([`Quadrature::with_reach`] of κ_l = 2 k̂_l, the level's precision and `reach`; Helmholtz
    /// CH4.7b2c): a level built where it has one takes it in place of counting its nodes again,
    /// and so its tables are those built without it bit for bit (the counts are the same function
    /// of κ_l, the precision and the reach). A level the store holds, or without a precision,
    /// ignores its entry.
    ///
    /// `halved` halves Yukawa's waves by their conjugate symmetry (`PlaneWaveLevel`'s module
    /// documentation, "Yukawa"; Helmholtz CH2.1d3d): every Yukawa level's nodes with an even α
    /// count keep half their values, and with them the shift tables; real and complex k's levels
    /// are the same either way. The store keys the setting.
    ///
    /// # Panics
    ///
    /// If the slices differ in length (`counted` may be empty), a precision is named on level 0
    /// or 1, a level with a precision and a domain has Re k̂ = 0, the reach is not finite or not
    /// above the source's reach, or a counted quadrature of a level built is not that level's
    /// (its κ, precision or reach differ).
    #[allow(
        clippy::too_many_arguments,
        reason = "the family's one build (CHA.5e) takes every input of its parts and the parts' map and store"
    )]
    pub fn build(
        k_root: Complex<f64>,
        degrees: &[usize],
        precisions: &[Option<Precision>],
        reach: f64,
        counted: &[Option<Quadrature>],
        halved: bool,
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self {
        assert_reach(reach);
        assert_eq!(
            precisions.len(),
            degrees.len(),
            "one precision per level: {} precisions, {} degrees",
            precisions.len(),
            degrees.len()
        );
        assert!(
            counted.is_empty() || counted.len() == degrees.len(),
            "no counted quadrature, or one entry per level: {} entries, {} degrees",
            counted.len(),
            degrees.len()
        );
        assert!(
            precisions.iter().take(2).all(Option::is_none),
            "no exponential M2L on levels 0 and 1: they have no V list"
        );
        let geometry = MergeGeometry::new();
        let specs: Vec<_> = precisions
            .iter()
            .enumerate()
            .map(|(l, precision)| precision.map(|q| (level_k_hat(k_root, l), degrees[l], q)))
            .collect();
        let keys: Vec<Option<PartKey>> = specs
            .iter()
            .map(|spec| {
                spec.map(|(k_hat, degree, precision)| PartKey::Waves {
                    k_hat: bits(k_hat),
                    degree,
                    precision,
                    reach: reach.to_bits(),
                    // The setting changes only Yukawa's levels (Helmholtz CH2.1d3d).
                    halved: halved && k_hat.re == 0.0,
                })
            })
            .collect();
        let number = store.map(TableStore::begin);
        let named: Vec<PartKey> = keys.iter().flatten().copied().collect();
        let mut found = match (store, number) {
            (Some(store), Some(number)) => store.get(&named, number).into_iter(),
            _ => vec![None; named.len()].into_iter(),
        };
        let found: Vec<Option<Arc<MergeLevel<T>>>> = keys
            .iter()
            .map(|key| {
                key.and_then(|_| found.next().expect("one lookup per key"))
                    .map(Stored::waves)
            })
            .collect();
        // The levels to build: those with a spec the store did not hold.
        let missing: Vec<_> = specs
            .iter()
            .zip(&found)
            .map(|(spec, found)| if found.is_some() { None } else { *spec })
            .collect();
        let handed: Vec<bool> = missing
            .iter()
            .enumerate()
            .map(|(l, spec)| spec.is_some() && counted.get(l).is_some_and(Option::is_some))
            .collect();
        let built = build_levels(&missing, counted, halved, &geometry, reach, parts);
        let mut report = vec![LevelBuild::default(); degrees.len()];
        let mut new = Vec::new();
        let levels = found
            .into_iter()
            .zip(built)
            .zip(&keys)
            .enumerate()
            .map(|(l, ((found, built), key))| match (found, built) {
                (Some(level), _) => {
                    report[l] = LevelBuild {
                        reused: 1,
                        bytes: level.bytes(),
                        ..LevelBuild::default()
                    };
                    Some(level)
                }
                (None, Some((level, seconds))) => {
                    let level = Arc::new(level);
                    report[l] = LevelBuild {
                        built: 1,
                        reused: 0,
                        seconds,
                        bytes: level.bytes(),
                    };
                    let key = key.expect("a built level has a key");
                    new.push((key, Stored::Waves(Arc::clone(&level))));
                    Some(level)
                }
                (None, None) => None,
            })
            .collect();
        if let (Some(store), Some(number)) = (store, number) {
            store.insert(new, number);
        }
        let report = TableBuild {
            levels: report,
            store_bytes: store.map(TableStore::bytes),
        };
        Self {
            levels,
            geometry,
            report,
            handed,
        }
    }

    /// Whether the build of `level` took the quadrature its caller counted (`build`'s
    /// `counted`; Helmholtz CH4.7b2c) rather than counting its nodes: `false` on a level taken
    /// from the store, without a quadrature, or out of range.
    pub fn took_counted_quadrature(&self, level: usize) -> bool {
        self.handed.get(level).copied().unwrap_or(false)
    }

    /// The build per level (Helmholtz CH2.2b3a): on each level with a quadrature its tables, one
    /// part, built or taken from the store, the parts' thread-seconds, the bytes; the store's
    /// bytes after the build, or `None` without one.
    pub fn build_report(&self) -> &TableBuild {
        &self.report
    }

    /// The level's merge tables, or `None` where it has no quadrature.
    pub fn level(&self, level: usize) -> Option<&MergeLevel<T>> {
        self.levels.get(level).and_then(Option::as_deref)
    }

    /// The level's precision, or `None` where it has no quadrature.
    pub fn precision(&self, level: usize) -> Option<Precision> {
        self.level(level).map(MergeLevel::precision)
    }

    /// The merge's accumulators and directions, the same on every level.
    pub fn geometry(&self) -> &MergeGeometry {
        &self.geometry
    }

    /// The levels of the tree.
    pub fn nlevels(&self) -> usize {
        self.levels.len()
    }

    /// The numerical tables and shifts allocated on this rank, excluding
    /// the local indices (CONVENTIONS §3.15).
    #[doc(hidden)]
    pub fn bytes_on_rank(&self) -> usize {
        self.levels
            .iter()
            .flatten()
            .map(|l| {
                l.tables.bytes_on_rank()
                    + l.source_shifts
                        .0
                        .iter()
                        .chain(&l.child_shifts.0)
                        .map(SharedValues::bytes_on_rank)
                        .sum::<usize>()
            })
            .sum()
    }

    /// The bytes of every level's tables and shifts.
    pub fn bytes(&self) -> usize {
        self.levels.iter().flatten().map(|l| l.bytes()).sum()
    }
}

/// The merge's shift offsets, the same on every level: the distinct source shifts (rotated
/// d in half box widths, up), in the order the directions' accumulators' slots first name
/// them, each direction's slots' indices into them, and the child shifts (d in box widths,
/// up), direction by direction, child by child.
struct ShiftOffsets {
    sources: Vec<([i64; 3], bool)>,
    source_index: Vec<[u16; SLOTS]>,
    children: Vec<([f64; 3], bool)>,
}

impl ShiftOffsets {
    fn new(geometry: &MergeGeometry) -> Self {
        let mut sources: Vec<([i64; 3], bool)> = Vec::new();
        let mut source_index = vec![[u16::MAX; SLOTS]; 6];
        for direction in Direction::ALL {
            let up = direction.is_up();
            for accumulator in geometry.accumulators(direction) {
                for &slot in &accumulator.slots {
                    let a = geometry::slot_coordinates(slot as usize);
                    // In half box widths, from the slot's centre to the parent's.
                    let key = (direction.rotate(a.map(|x| 5 - 2 * x)), up);
                    let index = sources.iter().position(|&k| k == key).unwrap_or_else(|| {
                        sources.push(key);
                        sources.len() - 1
                    });
                    source_index[direction.index()][slot as usize] =
                        u16::try_from(index).expect("fewer than 2¹⁶ shifts");
                }
            }
        }
        let mut children = Vec::with_capacity(6 * CHILDREN);
        for direction in Direction::ALL {
            for child in 0..CHILDREN {
                let b = geometry::child_bits(child);
                let d = direction.rotate(b.map(|x| (2 * x - 1) as f64 / 2.0));
                children.push((d, direction.is_up()));
            }
        }
        Self {
            sources,
            source_index,
            children,
        }
    }

    /// The shift tables per level: the source shifts, then the child shifts.
    fn len(&self) -> usize {
        self.sources.len() + self.children.len()
    }

    /// Shift `i` of [`len`](Self::len): its d in box widths and up.
    fn shift(&self, i: usize) -> ([f64; 3], bool) {
        match self.sources.get(i) {
            Some(&(d, up)) => (d.map(|x| x as f64 / 2.0), up),
            None => self.children[i - self.sources.len()],
        }
    }
}

/// The merge's tables of the levels `specs` names ((k̂, p, precision); `None` none), on
/// `parts` (the module documentation, "The build in parts"): every level with a
/// precision whose κ = 2k̂ lies in the tables, with its parts' thread-seconds, `None` elsewhere.
fn build_levels<T: RealScalar>(
    specs: &[Option<(Complex<f64>, usize, Precision)>],
    counted: &[Option<Quadrature>],
    halved: bool,
    geometry: &MergeGeometry,
    reach: f64,
    parts: &impl Parts,
) -> Vec<Option<(MergeLevel<T>, Duration)>> {
    let mut seconds = vec![Duration::ZERO; specs.len()];
    assert_reach(reach);
    // A level whose caller counted its quadrature takes it (Helmholtz CH4.7b2c); the others
    // count their nodes below.
    let given: Vec<Option<Quadrature>> = specs
        .iter()
        .enumerate()
        .map(|(l, spec)| {
            let (k_hat, _, precision) = (*spec)?;
            let quadrature = counted.get(l)?.as_ref()?;
            let kappa = k_hat * 2.0;
            assert!(
                quadrature.kappa().re.to_bits() == kappa.re.to_bits()
                    && quadrature.kappa().im.to_bits() == kappa.im.to_bits()
                    && quadrature.precision() == precision
                    && quadrature.reach().to_bits() == reach.to_bits(),
                "level {l}'s counted quadrature (κ {:?}, {:?}, reach {}) is not the level's \
                 (κ {kappa:?}, {precision:?}, reach {reach})",
                quadrature.kappa(),
                quadrature.precision(),
                quadrature.reach()
            );
            Some(quadrature.clone())
        })
        .collect();
    let nodes: Vec<Option<QuadratureNodes>> = specs
        .iter()
        .zip(&given)
        .map(|(spec, given)| {
            spec.filter(|_| given.is_none())
                .and_then(|(k_hat, _, precision)| {
                    QuadratureNodes::new(k_hat * 2.0, precision, reach)
                })
        })
        .collect();
    // 1. Every level's nodes' counts.
    let node_parts: Vec<(usize, usize)> = nodes
        .iter()
        .enumerate()
        .flat_map(|(l, n)| (0..n.as_ref().map_or(0, QuadratureNodes::len)).map(move |k| (l, k)))
        .collect();
    let counts = parts.map(node_parts.len(), &|i| {
        let clock = Instant::now();
        let (l, k) = node_parts[i];
        let counts = nodes[l]
            .as_ref()
            .expect("a part of a level with nodes")
            .counts(k);
        (counts, clock.elapsed())
    });
    for (&(l, _), (_, t)) in node_parts.iter().zip(&counts) {
        seconds[l] += *t;
    }
    let mut counts = counts.into_iter().map(|(c, _)| c);
    let quadratures: Vec<Option<Quadrature>> = nodes
        .into_iter()
        .zip(given)
        .map(|(n, given)| {
            given.or_else(|| {
                n.map(|n| {
                    let s = n.len();
                    n.with_counts(counts.by_ref().take(s).collect())
                })
            })
        })
        .collect();
    // 2. Every level's conversions and pair translation: each node's values, each frame's
    // rotation blocks.
    let layouts: Vec<Option<LevelLayout>> = quadratures
        .iter()
        .zip(specs)
        .map(|(quadrature, spec)| {
            quadrature.as_ref().map(|quadrature| {
                let (k_hat, p, _) = spec.expect("a level with a quadrature has a spec");
                LevelLayout::of_quadrature(k_hat, p, quadrature, halved)
            })
        })
        .collect();
    let level_parts: Vec<(usize, usize)> = layouts
        .iter()
        .enumerate()
        .flat_map(|(l, layout)| {
            (0..layout.as_ref().map_or(0, LevelLayout::parts)).map(move |i| (l, i))
        })
        .collect();
    let values = parts.map(level_parts.len(), &|j| {
        let clock = Instant::now();
        let (l, i) = level_parts[j];
        let part = layouts[l]
            .as_ref()
            .expect("a part of a level with a layout")
            .part::<T>(i);
        (part, clock.elapsed())
    });
    for (&(l, _), (_, t)) in level_parts.iter().zip(&values) {
        seconds[l] += *t;
    }
    let mut values = values.into_iter().map(|(v, _)| v);
    let tables: Vec<Option<PlaneWaveLevel<T>>> = layouts
        .into_iter()
        .map(|layout| {
            layout.map(|layout| {
                let n = layout.parts();
                layout.with_parts(values.by_ref().take(n).collect())
            })
        })
        .collect();
    // 3. Every level's shift tables.
    let offsets = ShiftOffsets::new(geometry);
    let shift_parts: Vec<(usize, usize)> = tables
        .iter()
        .enumerate()
        .filter(|(_, t)| t.is_some())
        .flat_map(|(l, _)| (0..offsets.len()).map(move |i| (l, i)))
        .collect();
    let shifts = parts.map(shift_parts.len(), &|j| {
        let clock = Instant::now();
        let (l, i) = shift_parts[j];
        let level = tables[l].as_ref().expect("a part of a level with tables");
        let (d, up) = offsets.shift(i);
        let mut factors = vec![T::zero(); level.wave_len()];
        level.shift_factors(d, up, &mut factors);
        (factors, clock.elapsed())
    });
    for (&(l, _), (_, t)) in shift_parts.iter().zip(&shifts) {
        seconds[l] += *t;
    }
    let mut shifts = shifts.into_iter().map(|(f, _)| owned(f));
    let sources = offsets.sources.len();
    tables
        .into_iter()
        .zip(specs)
        .zip(seconds)
        .map(|((tables, spec), seconds)| {
            tables.map(|tables| {
                let precision = spec.expect("a level with tables has a spec").2;
                let source_shifts = Shifts(shifts.by_ref().take(sources).collect());
                let child_shifts = Shifts(shifts.by_ref().take(offsets.children.len()).collect());
                let level = MergeLevel {
                    precision,
                    tables,
                    source_shifts,
                    source_index: offsets.source_index.clone(),
                    child_shifts,
                };
                (level, seconds)
            })
        })
        .collect()
}

/// `v` ⊙= `factors` value by value, complex, on split planes of equal length: per value
/// the real part re_v re_f − im_v im_f and the imaginary part re_v im_f + im_v re_f, each
/// product and sum rounded apart.
///
/// # Panics
///
/// If the slices differ in length or have an odd length.
pub fn shift<T: RealScalar>(v: &mut [T], factors: &[T]) {
    assert!(
        v.len() == factors.len() && v.len().is_multiple_of(2),
        "wave slice lengths"
    );
    let w = v.len() / 2;
    let (re, im) = v.split_at_mut(w);
    let (f_re, f_im) = factors.split_at(w);
    for i in 0..w {
        let (a, b) = (re[i], im[i]);
        re[i] = a * f_re[i] - b * f_im[i];
        im[i] = a * f_im[i] + b * f_re[i];
    }
}

/// `v` += `a` value by value.
///
/// # Panics
///
/// If the slices differ in length.
pub fn add<T: RealScalar>(v: &mut [T], a: &[T]) {
    assert_eq!(v.len(), a.len(), "wave slice lengths");
    for (x, &y) in v.iter_mut().zip(a) {
        *x = *x + y;
    }
}

#[test]
fn shared_wave_layout_requires_one_precision_per_level() {
    let read = |precisions: &[Option<Precision>]| {
        PlaneWaveM2l::<f64>::from_shared(
            Complex::new(1., 0.),
            &[0, 0],
            precisions,
            false,
            None,
            WaveParts {
                counts: vec![],
                nodes: vec![],
                angles: vec![],
                values: vec![],
            },
        )
    };
    assert_eq!(read(&[None, None]).nlevels(), 2);
    assert!(std::panic::catch_unwind(|| read(&[None])).is_err());
    assert!(std::panic::catch_unwind(|| read(&[Some(Precision::Iprec1), None])).is_err());
}
