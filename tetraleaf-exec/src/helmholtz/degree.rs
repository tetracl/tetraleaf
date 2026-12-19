//! The degree p_l of each level of a Helmholtz FMM (Helmholtz CH3.1a, calibrated in CH3.3,
//! its high-frequency branch refitted in CH4.3c2 and on the worst density in CH4.3c3, one degree
//! added to it in CH4.8b; docs/design/helmholtz-fmm-proposal.md §3.5; spike S7,
//! `spikes/truncation/SPIKE_REPORT.md` §3 and §8, question 1, signed off on 2026-10-29;
//! `tetraleaf-validate/results/helmholtz-ch3-3.md`,
//! `tetraleaf-validate/results/helmholtz-ch4-3c2.md`, `tetraleaf-validate/results/helmholtz-ch4-3c3.md`,
//! `tetraleaf-validate/results/helmholtz-ch4-8a.md`, `tetraleaf-validate/results/helmholtz-ch4-8b.md`).
//!
//! The degrees are a setting of the FMM, [`Degrees`]: by default a rule at a tolerance ε,
//! or degrees named per level, which tests and the calibration use. The rule is
//! [`degree`], [`DegreeRule::CALIBRATED`] at x = Re(k) a with a the circumradius √3 r_l of
//! the level's boxes and L = log₁₀(1/ε),
//!
//! ```text
//! p(x, ε) = max(⌈0.30 L² + 0.25 L + 2.60⌉,
//!               ⌈min(x + max(0, e(ε)) x^{1/3} + 2, x + 0.82 (ln 1/ε)^{2/3} x^{1/3})⌉ + 1),
//! e(ε) = 2.00 (ln 1/ε)^{2/3} − 0.55 L − 4.66,
//! ```
//!
//! a low-frequency plateau and a high-frequency branch with one degree of margin
//! ([`DegreeRule::margin`], Helmholtz CH4.8b, below); without the margin, calibrated in the full FMM
//! (the plateau and CH3.3's branch in Helmholtz CH3.3, the branch refitted in CH4.3c2 and
//! CH4.3c3): every degree the smallest that keeps the relative ℓ2 errors of φ and
//! ∇φ over 1,000 sampled targets within ε/2, on W1, W3 and W4 of proposal §9.1, one level
//! scanned at a time (the plateau on trees with every level at x ≤ 2.2, all levels together),
//! over 0.14 ≤ x ≤ 65 and 10⁻⁸ ≤ ε ≤ 10⁻³ (the plateau to 10⁻¹⁰; CH3.3), at x = 54,
//! 108 and 216 on W1 and the cube (CH4.3c2), and with W1's constant density at x = 6.8–216
//! (CH4.3c3); the rule is at least every measured degree.
//! That is the range the rule is measured on, D1's 10⁻⁸ ≤ ε ≤ 10⁻³
//! (Helmholtz CH4.0c, review 2026-11-12 M6); outside it the rule is an extrapolation. Below
//! 10⁻⁸ the constant density on W1 at kD = 100 misses ε in ℓ2, 1.5× at 10⁻⁹ and 3.4× at
//! 10⁻¹⁰, all from level 2 on the high-frequency branch (CH4.0b, report §4), although the
//! plateau alone was scanned to 10⁻¹⁰.
//!
//! ε is a relative ℓ2 tolerance, not a pointwise one (proposal §9.1, amended at Helmholtz
//! CH4.0b): the truncation is largest at targets and sources near a corner of their box, so
//! pointwise the errors reach 10–60 ε there, most from the coarsest level on the plateau
//! (`tetraleaf-validate/results/helmholtz-ch4-0b.md`). A worst box within ε takes the rule at
//! about ε/10 at 10⁻³ and 10⁻⁶ and ε/30 to ε/100 at 10⁻⁸ on W1.
//!
//! S7's closed form, [`s7_degree`], max(⌈6 log₁₀(1/ε)⌉ − 2, ⌈x + (ln 1/ε)^{2/3} x^{1/3}⌉),
//! was the default before CH3.3. It is the per-pair worst case (the worst of the 316
//! offsets and three placements, potential and gradient, per-pair relative ℓ2 norm, margin
//! ε/2). As a formula it lies at or above the calibrated rule (CH3.3's report compared them
//! for 10⁻¹⁸ ≤ ε ≤ 10⁻¹, the tests for 10⁻¹⁰ ≤ ε ≤ 10⁻³ and x ≤ 304), a comparison of two
//! formulas and not a range on which the calibrated rule is measured: about twice its plateau
//! at low frequency (34 against 15 at ε = 10⁻⁶), where the full FMM's errors lay 10³ to 10⁶
//! below ε (CH3.1c).
//!
//! The high-frequency branch is CH4.3c3's refit ([`DegreeRule::CH4_3C3`], before the
//! margin): the shape x + e(ε) x^{1/3} + d of CH3.3's, the excess e(ε) given a term linear in L and a constant
//! beside C (ln 1/ε)^{2/3} (CH4.3c2), fitted as the least total excess that covers every
//! measured degree: CH3.3's level scans, CH4.3c2's at x = 27–216 (W1 at kD = 250 and 500, the
//! cube at kD = 250, 500 and 1000, random charges) and CH4.3c3's with W1's constant density at
//! x = 6.8–216 (kD = 250, 500 and 1000), whose boxes' errors add coherently, so that the worst
//! density is among the points. It is capped by x + 0.82 (ln 1/ε)^{2/3} x^{1/3}, CH3.3's
//! branch ([`DegreeRule::CH3_3`]) with the least coefficient that admits a covering fit: the
//! constant density needs one degree above CH3.3's rule at x = 13.5 and 10⁻⁸. CH4.3c2's rule
//! ([`DegreeRule::CH4_3C2`], the random-charge fit raised by 2 by hand, capped by CH3.3's
//! branch) missed four of the constant density's degrees by one (x = 216 at 10⁻³ and 10⁻⁷,
//! x = 13.5 at 10⁻⁸) and over-resolved others by up to 2. Against it the refit is 0–2 degrees
//! lower at x ≤ 150, but one higher at x = 8–21 and ε ≤ 2 · 10⁻⁷ (x = 13.5 at 10⁻⁸ among them),
//! and −1 to +2 beyond x = 150. Spike S7's per-pair worst
//! case and the FMM's errors under it are CH4.3c3's report's. Beyond x = 216 it is an
//! extrapolation. The excess is taken at least 0 (outside the measured range, above about
//! ε = 2 · 10⁻³).
//!
//! The margin (Helmholtz CH4.8b, signed off at CH4.8a on #260, 2026-11-24): the branch above,
//! [`DegreeRule::CH4_3C3`], the default until CH4.8b, left W2 with the constant density (a dense
//! polar cap against a face of the root cube, its boxes' errors adding coherently over many levels)
//! outside ε in ℓ2 at kD = 500 (∇φ 1.28 ε at 10⁻³, 1.03 ε at 10⁻⁴) and its worst box above 100 ε
//! (101–166 ε at 10⁻⁶ to 10⁻⁸), the level scans having been made one level at a time on W1's
//! sphere. One degree more on every level of the branch (CH4.8a's `h1`) brought W2 within 0.48 ε
//! and 76.3 ε at all six ε at about 1.02× the time; CH4.8b verified it over W1–W3 with the
//! constant density at kD = 10–500 and over CH4.4a's random charges. The plateau is unchanged:
//! where the branch with its margin lies below it, the degree is the plateau's. As measured in
//! CH4.8a `h1` was the branch with d = 3 and no cap; it differs from the margin after the cap
//! only at isolated points where the cap binds (within x = 7.1–13.5 and ε ≤ 2 · 10⁻⁷; on the
//! tests' grid four points, x = 8.7–11.3), by one degree, below the waves' resolving degree p_w
//! there; at the levels of CH4.8a's trees the two never differ.
//!
//! Complex k took Re(k) a until Helmholtz CH5.1b ([`DegreeRule::CH2_3D2`]), provisionally: S7
//! found η = Im k / Re k = 0.1 within 10 degrees of real k. CH5.1b
//! (`tetraleaf-validate/results/helmholtz-ch5-1b.md`) found the constant density's ∇φ outside ε
//! under damping on every tree and machine class (up to 49.8 ε and a 3,310 ε box), from the fine
//! low-frequency levels' degrees (k a ≲ 16), which need 10–100× in ε from Im kD ≈ 10 on, a need
//! that does not grow with Im k. CH5.1b's default (signed off at CH5.1b, [`DegreeRule::CH5_1B`]
//! since CH5.4b2) takes every complex-k level at the rule p(Re(k) a, ε_l) at the tolerance of its own complex-k
//! term [`CH5_1B_COMPLEX`] (c = 12, c₂ = 0.10, F = 100; [`ComplexTerm`], [`ComplexDegrees::Scaled`]),
//! which the waves' quadrature reads too: 0 of 1,980 runs outside target on AVX-512, AVX2 and NEON.
//! [`ComplexDegrees`] keeps the alternatives CH5.1b measured: the rule's Yukawa term read at
//! κ = Im k (`Larger`, `Tightened`), both short of target.
//! The H5 gate found the term's linear ramp short of the need between its fit points Im kD 3 and 10
//! (W1's constant density at 500 + 7i, ∇φ at 10⁻⁵: 1.10 ε on AVX-512, 1.29 ε on NEON; review
//! 2026-12-06, M28). Helmholtz CH5.4a adds an opt-in field-norm part to [`ComplexTerm`]
//! ([`FieldNorm`]: the scale at least min(e^{s Im(k) a₀}, n |k| a₀), the model's need
//! min(e^{Im kD}, |k|D/2)). Helmholtz CH5.4b2 makes the model's constants the default's
//! ([`CH5_4B_COMPLEX`], [`FieldNorm::MODEL`]: S = max(ramp, min(e^{Im kD}, |k|D/2))), together with the
//! diagonal form's classes at the same ε_l (`DiagonalTolerance::Level`, the builder's default since
//! CH5.4b2); CH5.1b's rule stays as [`DegreeRule::CH5_1B`]. Helmholtz CH2.3h (group D,
//! `tetraleaf-validate/results/helmholtz-group-d.md`) drops CH5.1b's ramp ([`CH2_3H_COMPLEX`], the field-norm
//! part alone; review 2026-12-08, A23): within target on CH5.4b2's ends and CH5.1b's grid on every class;
//! CH5.4b2's rule stays as [`DegreeRule::CH5_4B`].
//!
//! The outputs asked (Helmholtz CH2.3h; review 2026-12-03, A17): Yukawa's term and complex k's serve ∇φ
//! (CH2.3f1: on the plateau φ stays within ε and the bound on CH2.3d2's worst trees), so a build without
//! gradients drops both ([`PotentialDegrees::Plateau`], [`DegreeRule::for_outputs`]): Yukawa on the
//! plateau at ε, complex k at Re(k) a and ε. Without gradients φ stays within 0.19 ε (§9.1's samples) and
//! 16.4 ε (worst box) on CH2.3d2's worst trees, CH2.1b's cases, CH5.4b2's ends and CH5.1b's grid on AVX-512,
//! AVX2 and NEON, the evaluation 0.867× the terms' on W1 and W3 at 10⁶.
//!
//! Trees sparser than the calibration's (Helmholtz CH2.3i, docs/helmholtz/tasks/CH2.3i.md): Yukawa's term
//! was fitted on trees of 16 points per leaf and more (mean points per occupied leaf n̄ ≥ 3.33), whose
//! deepest level with an M2L lies where the damping relieves it. At 2 points per leaf (W1 at 10⁵, n̄ = 1.31)
//! that level lies at κ a 2–7, and there the constant density's ∇φ missed the box bound (597 ε at κD = 1000
//! and 10⁻⁶, all of it on that level; 109 ε at κD = 300). [`SparseLeaves`] multiplies the term's scale by
//! max(1, n_c / n̄)^β ([`CH2_3I_SPARSE`]: n_c = 3.3, β = 2.5; [`DegreeRule::for_leaves`], n̄ all-reduced
//! in the build), so a tree at least as dense as n_c keeps the term as fitted, bit for bit. n̄ does not tell
//! a surface from a volume, and W3's sparse volume trees met ε and the bound without the factor (Helmholtz
//! CH2.3k, docs/helmholtz/tasks/CH2.3k.md): the factor applies unless the tree's occupied boxes grow by at least
//! [`SparseLeaves::volume_growth`] per level at its deepest well-filled level ([`TreeShape`]; [`CH2_3K_SPARSE`]:
//! g_c = 6, between a surface's 4 and a volume's 8).
//!
//! Yukawa (k = iκ) has Re(k) a = 0, so a rule without a Yukawa term puts it on the plateau on
//! every level ([`DegreeRule::CH4_8B`], the default until Helmholtz CH2.3d2). That
//! misses on the constant density (CH2.1b, CH2.1c: W1's ∇φ up to 2.84 ε at N = 10⁵ with 16 points
//! per leaf): the plateau was calibrated where the constant density's field is the coherent sum
//! over the whole domain, and under damping it is the sum over a ball of radius about 1/κ, so a
//! level's contributions weigh about κ a₀ more against it (a₀ the domain's circumradius). The
//! level scans of Helmholtz CH2.3d1 (`tetraleaf-validate/results/helmholtz-ch2-3d1.md`; 1,763
//! points over six trees, κD 10⁻²–10³) show it: on W1 with 16-point leaves the deepest level needs
//! +2, +3, +5, +8 over the plateau at 10⁻⁶ as κD grows 10, 30, 100, 300, while random charges stay
//! within +1 everywhere. [`DegreeRule::CH2_3D1`] adds the [`YukawaTerm`]: on Yukawa the plateau
//! at ε min(1, exp(c₂ κ a) / max(1, c κ a₀)), c = 0.5, c₂ = 0.15, which covers every scanned
//! degree but the plateau's own two at c κ a₀ ≤ 1. Helmholtz CH2.3d2
//! (`tetraleaf-validate/results/helmholtz-ch2-3d2.md`: W2 at a fixed N, its cap refined 100×, the
//! box measure, a large named domain) lowered c₂ to 0.10 ([`CH2_3D2_YUKAWA`]: the worst box of W1's
//! constant density with 16-point leaves, 103.5–122 ε at κD = 300–500, 10⁻⁸, lay on a level the
//! damping had loosened) and made the term the default, so [`Degrees::resolve`] reads the domain's
//! circumradius a₀ on Yukawa; [`degree`], which has no domain, stays the default at x = Re(k) a, the plateau on
//! Yukawa.
//!
//! Levels 0 and 1 get degree 0 under the rule: no V list lies above level 2, no X list
//! reaches a box on them and no W list holds one, so nothing reads their expansions; their
//! multipoles are only formed by M2M and their locals only passed down by L2L, as zeros.
//! The degrees depend on k, the domain and ε only (proposal §2, constraint 9).
//!
//! ```
//! use tetraleaf_exec::geometry::Domain;
//! use tetraleaf_exec::helmholtz::rules::{degree, s7_degree};
//! use tetraleaf_exec::helmholtz::{Degrees, Wavenumber};
//! use tetraleaf_octree::PhysicalBox;
//!
//! // Low frequency: the plateau ⌈0.30 · 36 + 0.25 · 6 + 2.60⌉ = 15 at ε = 10⁻⁶; S7's 34.
//! let k = Wavenumber::new(1.0, 0.0).unwrap();
//! assert_eq!(degree(&k, 0.01, 1e-6), 15);
//! assert_eq!(s7_degree(&k, 0.01, 1e-6), 34);
//!
//! // kD = 100 on the unit cube: level 2 has x = 100 · √3 / 8 ≈ 21.65 and e(10⁻⁶) =
//! // 2.00 · 13.8^{2/3} − 3.3 − 4.66 ≈ 3.56, so 21.65 + 3.56 · 21.65^{1/3} + 2 = 33.56, below
//! // the cap 21.65 + 0.82 · 13.8^{2/3} · 21.65^{1/3} = 34.81: 34, and the margin: 35; level 3
//! // (x ≈ 10.8) 10.83 + 3.56 · 10.83^{1/3} + 2 = 20.7: 21 + 1 = 22.
//! let k = Wavenumber::new(100.0, 0.0).unwrap();
//! let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
//! let degrees = Degrees::Tolerance(1e-6).resolve(&k, &domain, 4).unwrap();
//! assert_eq!(degrees, [0, 0, 35, 22]);
//! ```

use thiserror::Error;

use super::{Wavenumber, WavenumberKind};
use crate::geometry::{Domain, radius};

/// The degrees of an FMM's levels: a rule at a tolerance, or named per level (module
/// documentation).
#[derive(Clone, Debug, PartialEq)]
pub enum Degrees {
    /// [`degree`] at the tolerance ε, 0 < ε < 1, on levels ≥ 2; degree 0 on levels 0 and 1.
    Tolerance(f64),
    /// The degree of each level, from level 0; entries beyond the tree's levels are unused.
    PerLevel(Vec<usize>),
}

/// Why [`Degrees::resolve`] failed.
#[derive(Clone, Debug, Error, PartialEq)]
pub enum DegreeError {
    /// The tolerance is not in (0, 1).
    #[error("the tolerance must lie in (0, 1), got {0}")]
    Tolerance(f64),
    /// Fewer degrees named than the tree has levels.
    #[error("{given} degrees named for {levels} levels")]
    TooFewLevels {
        /// The degrees named.
        given: usize,
        /// The levels of the tree.
        levels: usize,
    },
}

impl Degrees {
    /// The degrees of the levels 0..`nlevels` of an octree on `domain` for `k`.
    ///
    /// # Errors
    ///
    /// [`DegreeError::Tolerance`] for a tolerance outside (0, 1) (NaN included), and
    /// [`DegreeError::TooFewLevels`] for fewer named degrees than levels.
    pub fn resolve(
        &self,
        k: &Wavenumber,
        domain: &Domain,
        nlevels: usize,
    ) -> Result<Vec<usize>, DegreeError> {
        self.resolve_with(&DegreeRule::CALIBRATED, k, domain, nlevels)
    }

    /// [`Degrees::resolve`] with `rule` in place of the default rule under a tolerance
    /// (Helmholtz CH4.3c2: `HelmholtzTuning::degree_rule`, for the measurements of a
    /// rule against another); named degrees are returned as they are. The degrees of
    /// [`Degrees::resolve_levels`].
    ///
    /// # Errors
    ///
    /// As [`Degrees::resolve`].
    pub fn resolve_with(
        &self,
        rule: &DegreeRule,
        k: &Wavenumber,
        domain: &Domain,
        nlevels: usize,
    ) -> Result<Vec<usize>, DegreeError> {
        self.resolve_levels(rule, k, domain, nlevels)
            .map(|levels| levels.degrees)
    }

    /// [`Degrees::resolve_with`]'s degrees with the levels' tolerances ε_l they meet
    /// ([`DegreeRule::level_tolerances`]; Helmholtz CHA.7f): the one derivation of ε_l, which
    /// `HelmholtzFmmBuilder` hands to the operator
    /// ([`HelmholtzOperator::with_level_tolerances`](super::HelmholtzOperator::with_level_tolerances)).
    /// Named degrees have no tolerance.
    ///
    /// # Errors
    ///
    /// As [`Degrees::resolve`].
    pub fn resolve_levels(
        &self,
        rule: &DegreeRule,
        k: &Wavenumber,
        domain: &Domain,
        nlevels: usize,
    ) -> Result<ResolvedDegrees, DegreeError> {
        match self {
            Self::Tolerance(epsilon) => {
                check_tolerance(*epsilon)?;
                let degrees = (0..nlevels)
                    .map(|l| {
                        if l < 2 {
                            0
                        } else {
                            rule.degree_for(
                                k,
                                circumradius(l, domain),
                                circumradius(0, domain),
                                *epsilon,
                            )
                        }
                    })
                    .collect();
                Ok(ResolvedDegrees {
                    degrees,
                    tolerances: Some(rule.level_tolerances(k, domain, nlevels, *epsilon)),
                })
            }
            Self::PerLevel(degrees) if degrees.len() < nlevels => Err(DegreeError::TooFewLevels {
                given: degrees.len(),
                levels: nlevels,
            }),
            Self::PerLevel(degrees) => Ok(ResolvedDegrees {
                degrees: degrees[..nlevels].to_vec(),
                tolerances: None,
            }),
        }
    }
}

/// The circumradius √3 r_l of level `level`'s boxes on `domain`, the a of [`DegreeRule::degree_for`].
fn circumradius(level: usize, domain: &Domain) -> f64 {
    3f64.sqrt() * radius(level, domain)
}

/// The degrees of an FMM's levels and the tolerances ε_l they meet ([`Degrees::resolve_levels`];
/// Helmholtz CHA.7f).
#[derive(Clone, Debug, PartialEq)]
pub struct ResolvedDegrees {
    /// The degree of each level, from level 0.
    pub degrees: Vec<usize>,
    /// The levels' tolerances under [`Degrees::Tolerance`], `None` for named degrees.
    pub tolerances: Option<LevelTolerances>,
}

/// An FMM's tolerance ε and the tolerance ε_l of each of its levels (Helmholtz CHA.7f): the degree
/// rule's term's ([`DegreeRule::level_tolerance`]), the tolerance a level's degree meets, which the
/// operator's exponential M2L (its precision, resolving degree and raise form, with a floor) and the
/// diagonal form's classes under `DiagonalTolerance::Level` read; ε on every level without a term.
#[derive(Clone, Debug, PartialEq)]
pub struct LevelTolerances {
    epsilon: f64,
    levels: Vec<f64>,
}

impl LevelTolerances {
    /// ε and the levels' ε_l, from level 0.
    ///
    /// # Panics
    ///
    /// Unless 0 < ε < 1 and every ε_l is finite and positive.
    pub fn new(epsilon: f64, levels: Vec<f64>) -> Self {
        assert!(
            check_tolerance(epsilon).is_ok(),
            "the tolerance must lie in (0, 1), got {epsilon}"
        );
        assert!(
            levels.iter().all(|e| e.is_finite() && *e > 0.0),
            "every level's tolerance must be finite and positive, got {levels:?}"
        );
        Self { epsilon, levels }
    }

    /// ε on each of `nlevels` levels: the tolerances without a term.
    ///
    /// # Panics
    ///
    /// Unless 0 < ε < 1.
    pub fn uniform(epsilon: f64, nlevels: usize) -> Self {
        Self::new(epsilon, vec![epsilon; nlevels])
    }

    /// The FMM's tolerance ε.
    pub fn epsilon(&self) -> f64 {
        self.epsilon
    }

    /// The tolerance ε_l of `level`.
    ///
    /// # Panics
    ///
    /// Beyond the levels given.
    pub fn level(&self, level: usize) -> f64 {
        self.levels[level]
    }

    /// Every level's ε_l, from level 0.
    pub fn levels(&self) -> &[f64] {
        &self.levels
    }
}

/// The default rule (module documentation), [`DegreeRule::CALIBRATED`] at x = Re(k) a, a
/// the circumradius of the level's boxes in the units of k. It has no domain, so on Yukawa it is
/// the plateau, without the default's Yukawa term, and on complex k the degree at ε, without the
/// default's complex-k term ([`DegreeRule::degree_for`] reads both).
///
/// # Panics
///
/// Unless 0 < ε < 1, and unless `circumradius` is finite and positive.
pub fn degree(k: &Wavenumber, circumradius: f64, epsilon: f64) -> usize {
    check_arguments(circumradius, epsilon);
    DegreeRule::CALIBRATED.degree(k.re() * circumradius, epsilon)
}

/// S7's closed form, max(⌈6 log₁₀(1/ε)⌉ − 2, ⌈x + (ln 1/ε)^{2/3} x^{1/3}⌉) at
/// x = Re(k) a, a the circumradius of the level's boxes in the units of k: the degree of
/// S7's per-pair worst case (module documentation), an upper bound of the full FMM's.
///
/// # Panics
///
/// Unless 0 < ε < 1, and unless `circumradius` is finite and positive.
pub fn s7_degree(k: &Wavenumber, circumradius: f64, epsilon: f64) -> usize {
    check_arguments(circumradius, epsilon);
    let floor = (6.0 * (1.0 / epsilon).log10()).ceil() - 2.0;
    let x = k.re() * circumradius;
    let high = (x + (1.0 / epsilon).ln().powf(2.0 / 3.0) * x.cbrt()).ceil();
    floor.max(high) as usize
}

/// A degree rule (module documentation): a low-frequency plateau and a high-frequency branch,
/// p(x, ε) = max(⌈γ L² + α L + β⌉, ⌈x + (C (ln 1/ε)^{2/3} + a L + b) x^{1/3} + d⌉ + m) at
/// x = Re(k) a and L = log₁₀(1/ε), the branch at most x + cap (ln 1/ε)^{2/3} x^{1/3} with a
/// cap before its ceiling, and m the margin after it. S7's shape (Helmholtz CH3.1a) and CH3.3's calibration have
/// a = b = d = 0 ([`DegreeRule::gd`]); S7's closed form is γ = 0, α = 6, β = −2, C = 1 up to the
/// ceilings, which here forgive 10⁻⁹, so that a value an integer up to rounding
/// (α log₁₀(10⁶) with α a multiple of 0.05) stays that integer. The branch's excess over x
/// linear in L (a, b; Helmholtz CH4.3c2, proposal §3.5) and the offset d were added by the
/// refit of the high-frequency levels, the margin m by Helmholtz CH4.8b.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DegreeRule {
    /// γ, the plateau's quadratic coefficient in L = log₁₀(1/ε).
    pub gamma: f64,
    /// α, the plateau's linear coefficient in L.
    pub alpha: f64,
    /// β, the plateau's offset.
    pub beta: f64,
    /// C, the coefficient of (ln 1/ε)^{2/3} in the high-frequency branch's excess over x per
    /// x^{1/3} (Gumerov and Duraiswami's and S7's shape).
    pub c: f64,
    /// a, the coefficient of L in the high-frequency branch's excess over x per x^{1/3}.
    pub a: f64,
    /// b, the constant of the high-frequency branch's excess over x per x^{1/3}.
    pub b: f64,
    /// d, a constant added to the high-frequency branch.
    pub d: f64,
    /// The cap: the high-frequency branch at most x + cap (ln 1/ε)^{2/3} x^{1/3} (before the
    /// ceiling), CH3.3's branch with cap = 0.80 (CH4.3c2's rule), 0.82 CH4.3c3's and the
    /// default's; `None` for none.
    pub cap: Option<f64>,
    /// Degrees added to the high-frequency branch after its cap and ceiling (Helmholtz CH4.8b):
    /// 1 in the default, 0 in the earlier rules.
    pub margin: usize,
    /// The Yukawa term (Helmholtz CH2.3d1): the plateau at a tolerance of κ a and κ a₀ on
    /// Yukawa's levels ([`YukawaTerm`]); `None` (as in [`DegreeRule::CH4_8B`]) leaves Yukawa on
    /// the plateau. The default has [`CH2_3D2_YUKAWA`] (Helmholtz CH2.3d2).
    pub yukawa: Option<YukawaTerm>,
    /// How complex k's degrees read the damping (Helmholtz CH5.1b, [`ComplexDegrees`]):
    /// [`ComplexDegrees::RealPart`] (the degrees at Re(k) a) unless named; the default has
    /// `Scaled(`[`CH5_4B_COMPLEX`]`)` (Helmholtz CH5.4b2).
    /// [`ComplexDegrees::Larger`] and [`ComplexDegrees::Tightened`] read the rule's Yukawa
    /// term at κ = Im k, and without one take Re(k) a; [`ComplexDegrees::Scaled`] carries its own
    /// term.
    pub complex: ComplexDegrees,
    /// How a build without gradients reads the terms (Helmholtz CH2.3h, [`PotentialDegrees`]):
    /// [`PotentialDegrees::Terms`] in every rule before CH2.3h, so its degrees do not depend on
    /// the outputs asked. [`DegreeRule::for_outputs`] gives the rule a build uses.
    pub potentials: PotentialDegrees,
    /// The Yukawa term's factor on trees sparser than its calibration's (Helmholtz CH2.3i,
    /// [`SparseLeaves`]; on volume trees none since Helmholtz CH2.3k), applied by
    /// [`DegreeRule::for_leaves`]; `None` in every rule before CH2.3i.
    /// The other methods read the rule as given, the term as for a tree at least as dense as n_c.
    pub sparse: Option<SparseLeaves>,
}

/// How a rule's degrees read the outputs a build asks for (Helmholtz CH2.3h,
/// docs/helmholtz/tasks/group-d.md): Yukawa's term and complex k's tighten the tolerance where the
/// field's norm is small against a level's contributions, which CH2.3f1 found to serve ∇φ alone: on
/// Yukawa's plateau φ stays within ε (ℓ2 at most 0.05 ε) and the box bound (at most 10.6 ε) on
/// CH2.3d2's worst trees on every class (`tetraleaf-validate/results/helmholtz-ch2-3f1.md` §5).
/// Without gradients a rule may drop them ([`DegreeRule::for_outputs`]); with gradients every choice
/// is the rule as written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PotentialDegrees {
    /// The terms as with gradients (every rule before Helmholtz CH2.3h).
    Terms,
    /// Without gradients no term: Yukawa on the plateau at ε, complex k at Re(k) a and ε
    /// ([`ComplexDegrees::RealPart`]). The default, [`DegreeRule::CALIBRATED`]'s.
    #[default]
    Plateau,
    /// Without gradients Yukawa on the plateau at ε, complex k at its term's field-norm part alone
    /// (the ramp's scale 1, [`ComplexTerm::without_ramp`]); a rule without a complex-k term reads
    /// complex k at Re(k) a, as [`PotentialDegrees::Plateau`].
    FieldNorm,
}

/// How a rule's degrees read complex k's damping (Helmholtz CH5.1b,
/// docs/helmholtz/tasks/CH5.1b.md): the rule p(x, ε) at x = Re(k) a, at ε or at a level's
/// tolerance ε_l. `Larger` and `Tightened` take ε_l from the rule's Yukawa term ([`YukawaTerm`])
/// at κ = Im k, ε_l = ε min(1, exp(c₂ Im(k) a) / max(1, c Im(k) a₀)); `Scaled` from its own
/// [`ComplexTerm`], which the waves' quadrature then reads too. Real k (ε_l = ε) and Yukawa (its
/// own term) are the same under every choice.
///
/// The default is the builder's, [`DegreeRule::CALIBRATED`]'s `Scaled(`[`CH5_4B_COMPLEX`]`)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ComplexDegrees {
    /// p(Re(k) a, ε): the damping not read (the superseded rules', as [`DegreeRule::CH2_3D2`]).
    RealPart,
    /// max(p(Re(k) a, ε), plateau(ε_l)): the larger of the real-k degree and Yukawa's at κ = Im k.
    /// One of CH5.1b's alternatives, not adopted (CH5.1b took [`ComplexDegrees::Scaled`]); kept as a
    /// measurement setting (Helmholtz CHA.5b; `helmholtz_boxes --complex larger`).
    Larger,
    /// p(Re(k) a, ε_l): the whole rule at Yukawa's tolerance, its term applied to complex k; at
    /// least [`ComplexDegrees::Larger`]'s, since the rule never falls as ε falls. CH5.1b's other
    /// alternative, not adopted; kept as a measurement setting (Helmholtz CHA.5b;
    /// `helmholtz_boxes --complex tightened`).
    Tightened,
    /// p(Re(k) a, ε_l) at a complex-k term's own tolerance ([`ComplexTerm`]), with or without the
    /// rule's Yukawa term (which then serves Yukawa alone).
    Scaled(ComplexTerm),
}

impl Default for ComplexDegrees {
    /// `Scaled(`[`CH2_3H_COMPLEX`]`)`, the complex term of [`DegreeRule::CALIBRATED`] (Helmholtz CH2.3h;
    /// `CH5_4B_COMPLEX` before).
    fn default() -> Self {
        Self::Scaled(CH2_3H_COMPLEX)
    }
}

impl ComplexDegrees {
    /// The complex-k term of [`ComplexDegrees::Scaled`], whose tolerance the waves and the form read
    /// too ([`DegreeRule::level_tolerance`]); `None` for the others.
    pub fn term(&self) -> Option<ComplexTerm> {
        match self {
            Self::Scaled(term) => Some(*term),
            _ => None,
        }
    }
}

/// A complex-k degree term (Helmholtz CH5.1b; its field-norm part Helmholtz CH5.4a): the tolerance
///
/// ```text
/// ε_l = ε min(1, exp(c₂ Im(k) a) / S),
/// S   = max(min(F, max(1, c Im(k) a₀)), min(exp(s Im(k) a₀), n |k| a₀)),
/// ```
///
/// the second term of S only with a [`FieldNorm`] (`norm`). Without it this is Yukawa's form
/// ([`YukawaTerm`]) at κ = Im k with the field's scale capped at F, CH5.1b's ramp: its level
/// studies found the constant density's ∇φ needing about the same tightening at every Im kD from 10
/// to 300 on W1, where Yukawa's scale grows with Im k. The ramp is linear in Im kD where the need is
/// exponential up to a cap that grows with |k|D, so alone it misses ε in a window (Im kD ≈ 5–9 at
/// Re kD ≥ 300; review 2026-12-06, M28); the field-norm part follows the need,
/// [`FieldNorm`]'s model. ε_l ≤ ε, ε_l = ε at Im k = 0, and ε_l is ε times a factor of k and the
/// radii, so the degree never falls as ε falls; a field-norm part only lowers ε_l.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ComplexTerm {
    /// c, the field's scale per Im(k) a₀.
    pub scale: f64,
    /// c₂, a level's damping per Im(k) a.
    pub damping: f64,
    /// F, the largest scale of the ramp.
    pub cap: f64,
    /// The field-norm part of the scale (Helmholtz CH5.4a), `None` for the ramp alone
    /// ([`CH5_1B_COMPLEX`]).
    pub norm: Option<FieldNorm>,
}

impl ComplexTerm {
    /// The term without CH5.1b's ramp (its cap F = 1, so the ramp's part of the scale is 1): with a
    /// [`FieldNorm`] the scale is the field-norm part alone (Helmholtz CH2.3h, review 2026-12-08, A23),
    /// without one ε_l = ε min(1, exp(c₂ Im(k) a)) = ε.
    pub const fn without_ramp(self) -> Self {
        Self { cap: 1.0, ..self }
    }

    /// The scale S at Im(k) a₀ and |k| a₀ (the domain's; the type's documentation).
    pub fn scale_at(&self, im_a0: f64, abs_a0: f64) -> f64 {
        let ramp = (self.scale * im_a0).max(1.0).min(self.cap.max(1.0));
        match &self.norm {
            Some(norm) => ramp.max(norm.scale_at(im_a0, abs_a0)),
            None => ramp,
        }
    }

    /// ε_l at Im(k) a (the level's), Im(k) a₀ and |k| a₀ (the domain's) and ε (the type's
    /// documentation).
    pub fn tolerance(&self, im_a: f64, im_a0: f64, abs_a0: f64, epsilon: f64) -> f64 {
        epsilon * ((self.damping * im_a).exp() / self.scale_at(im_a0, abs_a0)).min(1.0)
    }
}

/// The field-norm part of a complex-k term (Helmholtz CH5.4a, docs/helmholtz/tasks/CH5.4a.md):
/// min(exp(s Im(k) a₀), n |k| a₀). The model (review 2026-12-06, M28; proposal §3.5): for the unit
/// density on a sphere of radius R = D/2 the mean normal ∇φ at the surface is e^{2ix}/2 −
/// sin x e^{ix}/x at x = kR, about 1/2 for real k and about e^{−Im kD}/2 plus a floor 1/(|k|D) under
/// damping, so an unchanged absolute truncation error needs ε tightened by about min(e^{Im kD},
/// |k|D/2). With a₀ = D √3/2, the domain's circumradius, that is s = 2/√3 and n = 1/√3
/// ([`FieldNorm::MODEL`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldNorm {
    /// s, the exponential's rate per Im(k) a₀.
    pub rate: f64,
    /// n, the largest scale per |k| a₀.
    pub size: f64,
}

impl FieldNorm {
    /// The model's constants, s = 2/√3 and n = 1/√3: min(e^{Im kD}, |k|D/2) with D the side of the
    /// domain's cube.
    pub const MODEL: Self = Self {
        rate: 1.154_700_538_379_251_5,
        size: 0.577_350_269_189_625_8,
    };

    /// min(exp(s Im(k) a₀), n |k| a₀), at least 1.
    pub fn scale_at(&self, im_a0: f64, abs_a0: f64) -> f64 {
        (self.rate * im_a0).exp().min(self.size * abs_a0).max(1.0)
    }
}

/// CH2.3d1's Yukawa term ([`DegreeRule::CH2_3D1`]; its report): c = 0.5, c₂ = 0.15, fitted to
/// the FMM's level scans on Yukawa (W1, W3, W4's sphere and clusters at 10⁵ with the default leaves,
/// W1 and W3 with 16 points per leaf; κD 10⁻²–10³; both densities; 1,763 points at ε/2, one level
/// at a time): on the grid c ∈ {0.25, 0.35, 0.5, 0.75, 1}, c₂ ∈ {0, 0.1, …, 0.5}, the least c, and at
/// it the largest c₂, under which the term covers every point but those with c κ a₀ ≤ 1, where it is
/// the plateau (two, +1 at 10⁻⁶: the plateau's own misses).
pub const CH2_3D1_YUKAWA: YukawaTerm = YukawaTerm {
    scale: 0.5,
    damping: 0.15,
};

/// CH2.3d2's Yukawa term, the default's ([`DegreeRule::CALIBRATED`]; Helmholtz CH2.3d2,
/// `tetraleaf-validate/results/helmholtz-ch2-3d2.md`): [`CH2_3D1_YUKAWA`] with c₂ lowered from 0.15
/// to 0.10: at 0.10 the worst box of W1's constant density with 16-point leaves stays within the
/// bound of 100 ε over κD = 300–1000, where 0.15 loosens a damped level's tolerance too far (measured
/// at Helmholtz CH2.3d2). A smaller c₂ only lowers ε_l, so every degree CH2.3d1's term covered stays
/// covered.
pub const CH2_3D2_YUKAWA: YukawaTerm = YukawaTerm {
    scale: 0.5,
    damping: 0.10,
};

/// CH5.1b's complex-k term: [`CH5_4B_COMPLEX`] without its field-norm part, c = 12, c₂ = 0.10,
/// F = 100 ([`DegreeRule::CH5_1B`], `ComplexDegrees::Scaled`; Helmholtz CH5.1b,
/// `tetraleaf-validate/results/helmholtz-ch5-1b.md`). A superseded rule's term, kept for the
/// records' runs; its ramp is the default's. The ramp's shape: W1@16's levels need about 10× in
/// ε at Im kD ≈ 1–3 and about 100× from Im kD ≈ 10, not growing with Im k, so c = 12 puts
/// c Im(k) a₀ ≈ 10 at Im kD = 1 and at the cap F = 100 near Im kD = 10; c₂ is Yukawa's. The
/// waves read the term's ε_l too (clamped at min(ε, 10⁻⁸)).
pub const CH5_1B_COMPLEX: ComplexTerm = ComplexTerm {
    norm: None,
    ..CH5_4B_COMPLEX
};

/// CH5.4b2's complex-k term, the default's until Helmholtz CH2.3h ([`DegreeRule::CH5_4B`], `ComplexDegrees::Scaled`;
/// Helmholtz CH5.4a, CH5.4b1 and CH5.4b2, `tetraleaf-validate/results/helmholtz-ch5-4b1.md` and
/// `helmholtz-ch5-4b2.md`): [`CH5_1B_COMPLEX`]'s
/// ramp with the model's field-norm part [`FieldNorm::MODEL`] (s = 2/√3, n = 1/√3), so the scale is
/// S = max(min(100, 10.4 Im kD), min(e^{Im kD}, |k|D/2)) on a domain of side D. It covered the need
/// CH5.4b1 measured with the diagonal form's classes at ε_l (`DiagonalTolerance::Level`; least
/// factor 10–100 over the window Im kD 3–10, Re kD 100–500), together with the form at ε_l. Below
/// Im kD ≈ 3.65 the ramp is the larger, and the term gives [`CH5_1B_COMPLEX`]'s tolerances. The
/// ramp's c = 12, c₂ = 0.10 and F = 100 are CH5.1b's.
pub const CH5_4B_COMPLEX: ComplexTerm = ComplexTerm {
    scale: 12.0,
    damping: 0.10,
    cap: 100.0,
    norm: Some(FieldNorm::MODEL),
};

/// The default's complex-k term since Helmholtz CH2.3h (review 2026-12-08, A23;
/// `tetraleaf-validate/results/helmholtz-group-d.md`, docs/helmholtz/tasks/group-d.md, D-2): [`CH5_4B_COMPLEX`]
/// without CH5.1b's ramp ([`ComplexTerm::without_ramp`]), so the scale is the model's field-norm part
/// alone, min(e^{Im kD}, |k|D/2) at least 1, where the ramp tightened 10.4× at Im kD ≈ 1 against a
/// measured need of 1–2.7× (CH5.4b2). Within target on CH5.4b2's `ends` and CH5.1b's grid on AVX-512, AVX2
/// and NEON (∇φ at most 0.751 ε, worst box at most 62 ε; Kathleen 693680, locust).
pub const CH2_3H_COMPLEX: ComplexTerm = CH5_4B_COMPLEX.without_ramp();

/// Yukawa's degrees (k = iκ; Helmholtz CH2.3d1, docs/helmholtz/tasks/CH2.3d1.md): a level's
/// degree is the plateau at a tolerance tightened by the field's scale and loosened by the level's
/// damping,
///
/// ```text
/// ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)),
/// ```
///
/// a the level's circumradius and a₀ the domain's (level 0's), in the units of k. The plateau was
/// calibrated where the field of a constant density is the coherent sum of the whole domain's
/// (Laplace, low k); under damping it is the sum over a ball of radius about 1/κ, smaller by about
/// κ a₀ against the contributions one level's V offsets carry, whose own damping is only
/// exp(−c₂ κ a) of theirs. ε is relative to the field's norm, so a level must meet about ε / (c κ a₀)
/// of its own contributions until that damping wins (§5.5; the report's model, which random
/// charges, whose field cancels far away with or without damping, never needed). ε_l ≤ ε, so a
/// Yukawa level is never below the plateau; for c κ a₀ ≤ 1 it is the plateau; and ε_l is ε times
/// a factor of κ and the radii, so the degree never falls as ε falls.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct YukawaTerm {
    /// c, the field's scale per κ a₀.
    pub scale: f64,
    /// c₂, a level's damping per κ a.
    pub damping: f64,
}

impl YukawaTerm {
    /// ε_l at κ a (the level's), κ a₀ (the domain's) and ε (the type's documentation).
    pub fn tolerance(&self, kappa_a: f64, kappa_a0: f64, epsilon: f64) -> f64 {
        let scale = (self.scale * kappa_a0).max(1.0);
        epsilon * ((self.damping * kappa_a).exp() / scale).min(1.0)
    }
}

/// Yukawa's term on trees sparser than its calibration's (Helmholtz CH2.3i,
/// docs/helmholtz/tasks/CH2.3i.md): the term's scale c multiplied by
///
/// ```text
/// max(1, n_c / n̄)^β,
/// ```
///
/// n̄ the mean source points per occupied leaf of the tree (summed over the ranks, the input of
/// CH2.3g's spacing clause) and n_c the least n̄ of the trees the term was fitted on. The term was
/// fitted (CH2.3d1, CH2.3d2) on trees of 16 points per leaf and more, whose deepest level with an
/// M2L lies where the damping relieves it (κ a ≳ 8); with fewer points per leaf that level lies
/// deeper, at κ a of 2 to 7, and there the constant density's ∇φ needed the term's scale raised by a
/// factor between 4 and 8 (W1 at 10⁵ with 2 points per leaf, κD = 1000: level 7 all of the error). A tree
/// with n̄ ≥ n_c, the defaults' leaves among them, keeps the term as fitted, bit for bit. The factor
/// reads the tree's counts alone, never the charges (constraint 9), and is applied once, by
/// [`DegreeRule::for_leaves`].
///
/// With [`volume_growth`](Self::volume_growth) g_c (Helmholtz CH2.3k) the factor applies only to a tree read as a
/// surface: one whose [`TreeShape::growth`] is below g_c, or which has none. W1 at 2 points per leaf needed it;
/// W3, a volume, at 2 and 4 points per leaf met ε and the bound without it (CH2.3i §6), and n̄ does not tell the
/// two apart (1.31 and 1.22).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SparseLeaves {
    /// n_c, the mean points per occupied leaf at and above which the term stands as fitted.
    pub reference: f64,
    /// β, the factor's exponent.
    pub exponent: f64,
    /// g_c, the growth of the occupied boxes per level ([`TreeShape::growth`]) at and above which a tree is
    /// read as a volume and keeps the term as fitted (Helmholtz CH2.3k); `None` reads every tree as a surface
    /// (CH2.3i's factor, [`CH2_3I_SPARSE`]).
    pub volume_growth: Option<f64>,
}

impl SparseLeaves {
    /// max(1, n_c / n̄)^β; 1 where n̄ is not positive (a tree without points, or where no count
    /// is known).
    pub fn factor(&self, mean_points: f64) -> f64 {
        if mean_points > 0.0 {
            (self.reference / mean_points).max(1.0).powf(self.exponent)
        } else {
            1.0
        }
    }

    /// The factor on `tree`: [`SparseLeaves::factor`] at its mean points, unless its growth is at least
    /// [`volume_growth`](Self::volume_growth) (a volume: 1).
    pub fn factor_on(&self, tree: TreeShape) -> f64 {
        match (self.volume_growth, tree.growth) {
            (Some(limit), Some(growth)) if growth >= limit => 1.0,
            _ => self.factor(tree.mean_points),
        }
    }
}

/// The counts of a tree that [`DegreeRule::for_leaves`] reads (Helmholtz CH2.3i, CH2.3k), each summed over the
/// ranks, so every rank of a build reads the same (constraint 9).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TreeShape {
    /// n̄, the mean source points per leaf holding a source (CH2.3i; 0 without a source).
    pub mean_points: f64,
    /// g, the growth of the occupied boxes per level (Helmholtz CH2.3k): M_l / M_{l−1}, M_l the boxes of
    /// level l whose subtree holds a source point, at the deepest level l ≥ [`TreeShape::FIRST_LEVEL`] whose
    /// occupied boxes hold at least [`TreeShape::WELL_FILLED`] source points on average (counting the points of
    /// leaves at level l and below); about 4 on a surface and 8 in a volume. `None` where no such level is so
    /// filled.
    pub growth: Option<f64>,
}

impl TreeShape {
    /// n_g, the mean source points per occupied box of the level the growth is read at: an empty box there is
    /// a sampling accident (e^{−4}, about 2 %, for a box in a uniform volume).
    pub const WELL_FILLED: u64 = 4;

    /// The coarsest level the growth is read at: above it a body that spans the cube occupies nearly every box
    /// (a sphere of diameter D in its cube 56 of level 2's 64), so a surface grows there as a volume does. A
    /// tree too small to fill level 3 has no growth and is read as a surface.
    pub const FIRST_LEVEL: usize = 3;

    /// A tree known by its mean points alone, without a growth (read as a surface).
    pub const fn points(mean_points: f64) -> Self {
        Self {
            mean_points,
            growth: None,
        }
    }

    /// The tree of the occupied boxes per level `occupied` (M_l for l = 0, 1, …) and the source points in the
    /// leaves of each level and below `points` (S_l), both summed over the ranks, and the mean source points
    /// per occupied leaf: [`TreeShape::growth`] at the deepest level l ≥ [`TreeShape::FIRST_LEVEL`] with
    /// S_l ≥ n_g M_l > 0 and M_{l−1} > 0.
    pub fn of_counts(mean_points: f64, occupied: &[u64], points: &[u64]) -> Self {
        let growth = (Self::FIRST_LEVEL..occupied.len().min(points.len()))
            .rev()
            .find(|&l| {
                occupied[l] > 0
                    && occupied[l - 1] > 0
                    && points[l] >= Self::WELL_FILLED * occupied[l]
            })
            .map(|l| occupied[l] as f64 / occupied[l - 1] as f64);
        Self {
            mean_points,
            growth,
        }
    }
}

/// The default's factor on sparse trees until Helmholtz CH2.3k ([`DegreeRule::CH2_3I`]; Helmholtz CH2.3i,
/// `tetraleaf-validate/results/helmholtz-ch2-3i.md`): n_c = 3.3, the least n̄ of the term's calibration
/// trees (W3 at 10⁵ with 16 points per leaf, 3.33), and β = 2.5, which puts W1 at 10⁵ with 2 points per
/// leaf (n̄ = 1.31) at a factor of 10.1, where the measured need on the constant density at κD = 1000 was
/// 6–8 (a factor of 4 left its worst box at 133 ε, 8 at 59.7 ε).
pub const CH2_3I_SPARSE: SparseLeaves = SparseLeaves {
    reference: 3.3,
    exponent: 2.5,
    volume_growth: None,
};

/// The default's factor on sparse trees ([`DegreeRule::CALIBRATED`]; Helmholtz CH2.3k,
/// `tetraleaf-validate/results/helmholtz-ch2-3k.md`): [`CH2_3I_SPARSE`] on trees read as surfaces, none on trees
/// whose occupied boxes grow by g_c = 6 or more per level ([`TreeShape::growth`]): W1's trees grow by about 4,
/// W3's and the grid's by about 8.
pub const CH2_3K_SPARSE: SparseLeaves = SparseLeaves {
    volume_growth: Some(6.0),
    ..CH2_3I_SPARSE
};

impl DegreeRule {
    /// The default rule, calibrated in the full FMM (module documentation), every field a literal
    /// (Helmholtz CHA.5a; review 2026-12-08, P18):
    /// - the plateau γ = 0.30, α = 0.25, β = 2.60 (Helmholtz CH3.3,
    ///   `tetraleaf-validate/results/helmholtz-ch3-3.md`);
    /// - the high-frequency branch C = 2.00, a = −0.55, b = −4.66, d = 2, capped by
    ///   x + 0.82 (ln 1/ε)^{2/3} x^{1/3} (Helmholtz CH4.3c3, `helmholtz-ch4-3c3.md`);
    /// - one degree of margin on the branch (Helmholtz CH4.8b, `helmholtz-ch4-8b.md`);
    /// - on Yukawa the plateau with [`CH2_3D2_YUKAWA`] (Helmholtz CH2.3d2, `helmholtz-ch2-3d2.md`);
    /// - on complex k the rule at the tolerance of [`CH2_3H_COMPLEX`] (`ComplexDegrees::Scaled`: the
    ///   field-norm part of CH5.4b2's term alone, Helmholtz CH2.3h, `helmholtz-group-d.md`; CH5.4b2's
    ///   [`CH5_4B_COMPLEX`] before);
    /// - without gradients no term ([`PotentialDegrees::Plateau`]: Yukawa on the plateau at ε, complex k
    ///   at Re(k) a and ε; Helmholtz CH2.3h);
    /// - on trees sparser than the term's calibration its scale raised by [`CH2_3K_SPARSE`] where the tree is
    ///   read as a surface ([`DegreeRule::for_leaves`]; Helmholtz CH2.3i, CH2.3k).
    ///
    /// The superseded rules below are this one with the fields that differed, kept for the
    /// records' runs; those before CH2.3h derive from [`DegreeRule::CH5_4B`] (the terms read with and
    /// without gradients alike, as run), and none has the factor on sparse trees.
    pub const CALIBRATED: Self = Self {
        gamma: 0.30,
        alpha: 0.25,
        beta: 2.60,
        c: 2.00,
        a: -0.55,
        b: -4.66,
        d: 2.0,
        cap: Some(0.82),
        margin: 1,
        yukawa: Some(CH2_3D2_YUKAWA),
        complex: ComplexDegrees::Scaled(CH2_3H_COMPLEX),
        potentials: PotentialDegrees::Plateau,
        sparse: Some(CH2_3K_SPARSE),
    };

    /// The default before Helmholtz CH2.3k (CH2.3i's rule): [`DegreeRule::CALIBRATED`] with the factor on every
    /// sparse tree, surface or volume ([`CH2_3I_SPARSE`]; `--rule ch2-3i`).
    pub const CH2_3I: Self = Self {
        sparse: Some(CH2_3I_SPARSE),
        ..Self::CALIBRATED
    };

    /// The default before Helmholtz CH2.3i (group D's rule): [`DegreeRule::CALIBRATED`] without the
    /// factor on sparse trees, so the Yukawa term as fitted on every tree (`--rule ch2-3h`).
    pub const CH2_3H: Self = Self {
        sparse: None,
        ..Self::CALIBRATED
    };

    /// CH5.4b2's rule, the default before Helmholtz CH2.3h: [`DegreeRule::CALIBRATED`] with complex k at
    /// [`CH5_4B_COMPLEX`]'s tolerance (CH5.1b's ramp beside the field-norm part) and the terms read alike
    /// with and without gradients ([`PotentialDegrees::Terms`]). Kept for the runs before and after
    /// CH2.3h (`--rule ch5-4b`).
    pub const CH5_4B: Self = Self {
        complex: ComplexDegrees::Scaled(CH5_4B_COMPLEX),
        potentials: PotentialDegrees::Terms,
        ..Self::CH2_3H
    };

    /// CH2.3h's first candidate without gradients, as measured ([`PotentialDegrees::Plateau`] on
    /// [`DegreeRule::CH5_4B`]): no term where no gradients are asked (`--rule ch2-3h-plateau`). Adopted
    /// into [`DegreeRule::CALIBRATED`] (group D's D-1).
    pub const CH2_3H_PLATEAU: Self = Self {
        potentials: PotentialDegrees::Plateau,
        ..Self::CH5_4B
    };

    /// CH2.3h's second candidate without gradients, as measured ([`PotentialDegrees::FieldNorm`] on
    /// [`DegreeRule::CH5_4B`]): Yukawa on the plateau and complex k at its term's field-norm part where
    /// no gradients are asked (`--rule ch2-3h-fieldnorm`); not needed (the plateau passed D-1).
    pub const CH2_3H_FIELD_NORM: Self = Self {
        potentials: PotentialDegrees::FieldNorm,
        ..Self::CH5_4B
    };

    /// CH2.3h's candidate for complex k with gradients (A23), as measured: [`DegreeRule::CH5_4B`] with
    /// complex k at [`CH2_3H_COMPLEX`]'s tolerance, the field-norm part alone (`--rule ch2-3h-norm`).
    /// Adopted into [`DegreeRule::CALIBRATED`] (group D's D-2).
    pub const CH2_3H_NORM: Self = Self {
        complex: ComplexDegrees::Scaled(CH2_3H_COMPLEX),
        ..Self::CH5_4B
    };

    /// CH5.1b's rule: [`DegreeRule::CALIBRATED`] with complex k at the tolerance of
    /// [`CH5_1B_COMPLEX`] (`ComplexDegrees::Scaled`; Helmholtz CH5.1b,
    /// `tetraleaf-validate/results/helmholtz-ch5-1b.md`). Superseded (`--rule ch5-1b`).
    pub const CH5_1B: Self = Self {
        complex: ComplexDegrees::Scaled(CH5_1B_COMPLEX),
        ..Self::CH5_4B
    };

    /// CH2.3d2's rule: [`DegreeRule::CALIBRATED`] with complex k at Re(k) a
    /// (`ComplexDegrees::RealPart`); on Yukawa the plateau with [`CH2_3D2_YUKAWA`] (Helmholtz
    /// CH2.3d2, `tetraleaf-validate/results/helmholtz-ch2-3d2.md`). Superseded.
    pub const CH2_3D2: Self = Self {
        complex: ComplexDegrees::RealPart,
        ..Self::CH5_4B
    };

    /// CH4.8b's rule (Helmholtz CH4.8b, CH4.8a's `h1`, `tetraleaf-validate/results/helmholtz-ch4-8a.md`
    /// and `helmholtz-ch4-8b.md`): [`DegreeRule::CALIBRATED`] without its terms, so Yukawa on the
    /// plateau and complex k at Re(k) a; the default's degrees for real k. Superseded.
    pub const CH4_8B: Self = Self {
        yukawa: None,
        complex: ComplexDegrees::RealPart,
        ..Self::CH5_4B
    };

    /// CH2.3d1's rule (Helmholtz CH2.3d1, `tetraleaf-validate/results/helmholtz-ch2-3d1.md`):
    /// [`DegreeRule::CH4_8B`] for real and complex k, the plateau plus [`CH2_3D1_YUKAWA`] on Yukawa
    /// (c₂ = 0.15). Opt-in; CH2.3d2 made the term the default with c₂ = 0.10
    /// ([`DegreeRule::CALIBRATED`]), so this rule's Yukawa degrees are at most the default's.
    pub const CH2_3D1: Self = Self {
        yukawa: Some(CH2_3D1_YUKAWA),
        complex: ComplexDegrees::RealPart,
        ..Self::CH5_4B
    };

    /// CH4.3c3's rule (Helmholtz CH4.3c3, `tetraleaf-validate/results/helmholtz-ch4-3c3.md`):
    /// [`DegreeRule::CALIBRATED`]'s plateau and branch without its margin and terms (the branch
    /// refitted on the worst density). Superseded.
    pub const CH4_3C3: Self = Self {
        margin: 0,
        yukawa: None,
        complex: ComplexDegrees::RealPart,
        ..Self::CH5_4B
    };

    /// CH4.3c2's rule (Helmholtz CH4.3c2, `tetraleaf-validate/results/helmholtz-ch4-3c2.md`):
    /// [`DegreeRule::CALIBRATED`]'s plateau and the branch fitted to random charges, C = 2.30,
    /// a = −0.75, b = −5.73, d = 5 (the fit's 3 raised by 2 by hand for W1's constant density),
    /// capped by CH3.3's branch (cap = 0.80), no margin or terms. Superseded.
    pub const CH4_3C2: Self = Self {
        c: 2.30,
        a: -0.75,
        b: -5.73,
        d: 5.0,
        cap: Some(0.80),
        margin: 0,
        yukawa: None,
        complex: ComplexDegrees::RealPart,
        ..Self::CH5_4B
    };

    /// CH3.3's calibrated rule (Helmholtz CH3.3, `tetraleaf-validate/results/helmholtz-ch3-3.md`):
    /// γ = 0.30, α = 0.25, β = 2.60, C = 0.80. Superseded.
    pub const CH3_3: Self = Self::gd(0.30, 0.25, 2.60, 0.80);
    /// The rule of S7's shape, max(⌈γ L² + α L + β⌉, ⌈x + C (ln 1/ε)^{2/3} x^{1/3}⌉): a = b =
    /// d = 0, no cap and no margin.
    pub const fn gd(gamma: f64, alpha: f64, beta: f64, c: f64) -> Self {
        Self {
            gamma,
            alpha,
            beta,
            c,
            a: 0.0,
            b: 0.0,
            d: 0.0,
            cap: None,
            margin: 0,
            yukawa: None,
            complex: ComplexDegrees::RealPart,
            potentials: PotentialDegrees::Terms,
            sparse: None,
        }
    }

    /// The rule a build uses on `tree` (its counts summed over the ranks; Helmholtz CH2.3i, CH2.3k,
    /// [`SparseLeaves`], [`TreeShape`]): with a Yukawa term and a factor, the
    /// term's scale c multiplied by [`SparseLeaves::factor_on`]; the result has no factor, so it is its
    /// own `for_leaves`. A rule without either is returned without its factor and otherwise as it
    /// is. The term is Yukawa's, so the factor reaches complex k only under the measurement settings
    /// [`ComplexDegrees::Larger`] and [`ComplexDegrees::Tightened`], which read it there. A function of the rule and the agreed count alone, so every rank of a build resolves the
    /// same degrees (constraint 9).
    pub fn for_leaves(&self, tree: TreeShape) -> Self {
        let yukawa = match (self.yukawa, self.sparse) {
            (Some(term), Some(sparse)) => Some(YukawaTerm {
                scale: term.scale * sparse.factor_on(tree),
                ..term
            }),
            (yukawa, _) => yukawa,
        };
        Self {
            yukawa,
            sparse: None,
            ..*self
        }
    }

    /// The rule a build uses for the outputs it asks (Helmholtz CH2.3h, [`PotentialDegrees`]): with
    /// gradients this rule; without, under [`PotentialDegrees::Plateau`] this rule without its
    /// Yukawa term and with complex k at Re(k) a, under [`PotentialDegrees::FieldNorm`] without its
    /// Yukawa term and with complex k's term without its ramp ([`ComplexTerm::without_ramp`]; complex
    /// k at Re(k) a where the rule has no such term). The result reads the terms alike with and
    /// without gradients, so it is its own `for_outputs`. A function of the rule and the outputs
    /// alone, so every rank of a build resolves the same degrees (constraint 9).
    pub fn for_outputs(&self, gradients: bool) -> Self {
        let complex = match (self.potentials, self.complex) {
            _ if gradients => return *self,
            (PotentialDegrees::Terms, _) => return *self,
            (PotentialDegrees::Plateau, _) => ComplexDegrees::RealPart,
            (PotentialDegrees::FieldNorm, ComplexDegrees::Scaled(term)) => {
                ComplexDegrees::Scaled(term.without_ramp())
            }
            (PotentialDegrees::FieldNorm, _) => ComplexDegrees::RealPart,
        };
        Self {
            yukawa: None,
            complex,
            potentials: PotentialDegrees::Terms,
            ..*self
        }
    }

    /// The plateau ⌈γ L² + α L + β⌉ with L = log₁₀(1/ε), at least 0.
    pub fn plateau(&self, epsilon: f64) -> usize {
        let l = (1.0 / epsilon).log10();
        rounded_up((self.gamma * l + self.alpha) * l + self.beta)
    }

    /// The high-frequency branch's excess over x per x^{1/3} at ε,
    /// C (ln 1/ε)^{2/3} + a L + b.
    pub fn excess(&self, epsilon: f64) -> f64 {
        let inverse = 1.0 / epsilon;
        self.c * inverse.ln().powf(2.0 / 3.0) + self.a * inverse.log10() + self.b
    }

    /// The high-frequency branch ⌈x + max(0, C (ln 1/ε)^{2/3} + a L + b) x^{1/3} + d⌉, at least
    /// 0: the excess taken at least 0, so that no ε puts the branch below x + d; with a cap at
    /// most ⌈x + cap (ln 1/ε)^{2/3} x^{1/3}⌉; then the margin added.
    pub fn high(&self, x: f64, epsilon: f64) -> usize {
        let branch = x + self.excess(epsilon).max(0.0) * x.cbrt() + self.d;
        let capped = match self.cap {
            Some(cap) => branch.min(x + cap * (1.0 / epsilon).ln().powf(2.0 / 3.0) * x.cbrt()),
            None => branch,
        };
        rounded_up(capped) + self.margin
    }

    /// The larger of [`DegreeRule::plateau`] and [`DegreeRule::high`].
    pub fn degree(&self, x: f64, epsilon: f64) -> usize {
        self.plateau(epsilon).max(self.high(x, epsilon))
    }

    /// The tolerance ε_l a level's degree meets and the operator reads (Helmholtz CHA.7f, the one
    /// derivation; [`LevelTolerances`]): on complex k under [`ComplexDegrees::Scaled`] the complex-k
    /// term's [`ComplexTerm::tolerance`] at Im(k) a, Im(k) a₀ and |k| a₀; on Yukawa with a term the
    /// term's [`YukawaTerm::tolerance`] at κ a and κ a₀; else ε, also on complex k under
    /// [`ComplexDegrees::Larger`] and [`ComplexDegrees::Tightened`], whose degrees read the Yukawa
    /// term but whose waves and form take ε (CH5.1b's measurement rules). `circumradius` is a, the
    /// level's, and `domain_circumradius` a₀, the domain's, in the units of k.
    pub fn level_tolerance(
        &self,
        k: &Wavenumber,
        circumradius: f64,
        domain_circumradius: f64,
        epsilon: f64,
    ) -> f64 {
        let (im_a, im_a0) = (k.im() * circumradius, k.im() * domain_circumradius);
        match (k.kind(), self.complex, &self.yukawa) {
            (WavenumberKind::Complex, ComplexDegrees::Scaled(term), _) => {
                let abs_a0 = k.re().hypot(k.im()) * domain_circumradius;
                term.tolerance(im_a, im_a0, abs_a0, epsilon)
            }
            (WavenumberKind::Yukawa, _, Some(term)) => term.tolerance(im_a, im_a0, epsilon),
            _ => epsilon,
        }
    }

    /// [`DegreeRule::level_tolerance`] on each of the levels 0..`nlevels` of an octree on `domain`
    /// at the FMM's tolerance ε, a = √3 r_l and a₀ = √3 r₀ as [`Degrees::resolve_levels`]' degrees
    /// read them.
    ///
    /// # Panics
    ///
    /// Unless 0 < ε < 1.
    pub fn level_tolerances(
        &self,
        k: &Wavenumber,
        domain: &Domain,
        nlevels: usize,
        epsilon: f64,
    ) -> LevelTolerances {
        let a0 = circumradius(0, domain);
        LevelTolerances::new(
            epsilon,
            (0..nlevels)
                .map(|l| self.level_tolerance(k, circumradius(l, domain), a0, epsilon))
                .collect(),
        )
    }

    /// A level's degree for k: on Yukawa with a term, [`DegreeRule::plateau`] at the term's
    /// [`YukawaTerm::tolerance`]; on complex k with a term, by [`DegreeRule::complex`] (Helmholtz
    /// CH5.1b); else [`DegreeRule::degree`] at x = Re(k) a. `circumradius` is a,
    /// the level's, and `domain_circumradius` a₀, the domain's (level 0's), in the units of k. Under
    /// [`ComplexDegrees::Scaled`] and on Yukawa with a term the tolerance is
    /// [`DegreeRule::level_tolerance`]'s.
    pub fn degree_for(
        &self,
        k: &Wavenumber,
        circumradius: f64,
        domain_circumradius: f64,
        epsilon: f64,
    ) -> usize {
        let x = k.re() * circumradius;
        let level = || self.level_tolerance(k, circumradius, domain_circumradius, epsilon);
        let yukawa = |term: &YukawaTerm| {
            term.tolerance(k.im() * circumradius, k.im() * domain_circumradius, epsilon)
        };
        match (k.kind(), self.complex, &self.yukawa) {
            (WavenumberKind::Complex, ComplexDegrees::Scaled(_), _) => self.degree(x, level()),
            (WavenumberKind::Yukawa, _, Some(_)) => self.plateau(level()),
            (WavenumberKind::Complex, ComplexDegrees::Larger, Some(term)) => {
                self.degree(x, epsilon).max(self.plateau(yukawa(term)))
            }
            (WavenumberKind::Complex, ComplexDegrees::Tightened, Some(term)) => {
                self.degree(x, yukawa(term))
            }
            _ => self.degree(x, epsilon),
        }
    }
}

/// ⌈v − 10⁻⁹⌉, at least 0.
fn rounded_up(v: f64) -> usize {
    (v - 1e-9).ceil().max(0.0) as usize
}

/// Panics unless 0 < ε < 1 and the circumradius is finite and positive.
fn check_arguments(circumradius: f64, epsilon: f64) {
    assert!(
        check_tolerance(epsilon).is_ok(),
        "the tolerance must lie in (0, 1), got {epsilon}"
    );
    assert!(
        circumradius.is_finite() && circumradius > 0.0,
        "the circumradius must be finite and positive, got {circumradius}"
    );
}

fn check_tolerance(epsilon: f64) -> Result<(), DegreeError> {
    if epsilon > 0.0 && epsilon < 1.0 {
        Ok(())
    } else {
        Err(DegreeError::Tolerance(epsilon))
    }
}
