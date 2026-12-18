//! The operator's diagonal M2L (Helmholtz CH4.2b1): the rule per level (the classes with
//! E(l, c) ≤ θ ε by the constants of the transfer functions' build (Helmholtz CH4.2c2), none
//! when off, without a tolerance, in f32 below 10⁻⁴, on levels whose M2L is not RCR's, or where
//! the scratch budget binds), and the pair body against Rotation's within 2E in the measure of
//! CH1.3d1 (P2M of charges in the source box, L2P at points of the target box, relative ℓ2 of
//! the potential), with the classes on RCR Rotation's bits, by both builds. The level call in
//! the FMM is tested in `tests/helmholtz_fmm.rs` (`check_diagonal`).

use tetraleaf_exec::geometry::{self, Domain, radius};
use tetraleaf_exec::helmholtz::rules::{
    CH5_1B_COMPLEX, CH5_4B_COMPLEX, DEFAULT_DIAGONAL_BUILD, DEFAULT_DIAGONAL_DAMPING,
    DIAGONAL_F32_MIN_TOLERANCE, degree, diagonal_auto_in_range, diagonal_beats_rcr,
    diagonal_chunk_targets, diagonal_rule_classes, s7_degree,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, ComplexDegrees, ComplexTerm, DampingFactor, DegreeRule, Densities,
    DiagonalCosts, DiagonalShape, DiagonalTolerance, FieldNorm, HelmholtzDiagonal, HelmholtzM2l,
    HelmholtzOperator, LevelTolerances, TransferBuild, Wavenumber,
};
use tetraleaf_math::Complex;
use tetraleaf_octree::{MortonKey, PhysicalBox, morton};
use tetraleaf_plan::operator::{FmmSizes, PairOperator};
use tetraleaf_ref::helmholtz::diagonal::azimuth_count;
use tetraleaf_ref::helmholtz::diagonal::{BoundConstants, THETA, class_of, classes};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::classes::{ClassM2l as Classes, CubeTransforms};
use tetraleaf_tables::helmholtz::diagonal::{
    BLOCK_BOXES, Conversions, Signatures, class_bounds, class_bounds_damped, scratch_shape,
    scratch_shape_without_tables,
};

use super::common::{Signed, SplitMix64};

const LEVELS: usize = 5;

/// The tolerance of the tests' rule: at k = 40 on the unit cube level 2 (k a = 8.7) takes the
/// far classes and leaves the nearest on RCR.
const EPSILON: f64 = 1e-4;

fn domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
}

/// S7's per-pair degrees at ε (the tests are single pairs).
fn degrees(k: &Wavenumber, epsilon: f64) -> Vec<usize> {
    (0..LEVELS)
        .map(|l| match l {
            0 | 1 => 0,
            _ => s7_degree(k, 3f64.sqrt() * radius(l, &domain()), epsilon),
        })
        .collect()
}

fn operator<T: tetraleaf_exec::operator::SimdScalar>(
    k: Wavenumber,
    kind: ChargeKind,
    m: usize,
    diagonal: HelmholtzDiagonal,
) -> HelmholtzOperator<T> {
    let densities = Densities::new(k.kind(), kind, m);
    HelmholtzOperator::<T>::new(k, densities, &domain(), &degrees(&k, EPSILON), false, 64)
        .unwrap()
        .with_m2l(HelmholtzM2l::Rotation, 0)
        .with_diagonal(diagonal)
}

/// The level's wavenumber in its units, k r_l.
fn k_hat(k: &Wavenumber, level: usize) -> Complex<f64> {
    let r = radius(level, &domain());
    Complex::new(k.re() * r, k.im() * r)
}

/// The class index (into `classes()`) of the V offset o.
fn class_index(o: [i64; 3]) -> usize {
    let (rep, _) = class_of(o.map(|x| x as i32));
    classes()
        .iter()
        .position(|c| c.representative == rep)
        .expect("every V offset has a class")
}

/// The rule's classes per level: those with E ≤ θ ε by the constants of the build, the same as
/// `diagonal_rule_classes`; the interpolated build's (C_T = 0.23) a subset of the direct build's
/// (0.15) on every level, and fewer on some (Helmholtz CH4.2c2).
#[test]
fn the_rule_takes_the_classes_within_the_bound() {
    let mut fewer = 0;
    for (re, im) in [(40.0, 0.0), (40.0, 4.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        let p = degrees(&k, EPSILON);
        let mut by_build = Vec::new();
        for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
            let op = operator::<f64>(
                k,
                ChargeKind::Complex,
                1,
                HelmholtzDiagonal::Tolerance(EPSILON),
            )
            .with_diagonal_build(build);
            assert_eq!(op.diagonal_build(), build);
            let mut some_level = false;
            let mut levels = Vec::new();
            for (l, &p_l) in p.iter().enumerate() {
                let expected: Vec<usize> = if l < 2 {
                    Vec::new()
                } else {
                    class_bounds(p_l, k_hat(&k, l), build.bound_constants(false))
                        .iter()
                        .enumerate()
                        .filter(|&(_, &e)| e <= THETA * EPSILON)
                        .map(|(c, _)| c)
                        .collect()
                };
                if l >= 2 {
                    assert_eq!(
                        diagonal_rule_classes::<f64>(
                            p_l,
                            k_hat(&k, l),
                            EPSILON,
                            build,
                            DampingFactor::S6
                        ),
                        expected
                    );
                }
                let got = op.diagonal_classes(l).unwrap_or_default();
                println!("k = {re} + {im}i, {build:?}, level {l}, p {p_l}: classes {got:?}");
                assert_eq!(got, expected, "{build:?}, level {l}");
                some_level |= !got.is_empty();
                // The M2L reported stays Rotation's (the RCR pairs of the level).
                assert_eq!(op.m2l_on(l), HelmholtzM2l::Rotation);
                levels.push(got);
            }
            assert!(some_level, "{build:?}: some level takes the diagonal form");
            by_build.push(levels);
        }
        for (l, (direct, interpolated)) in by_build[0].iter().zip(&by_build[1]).enumerate() {
            assert!(
                interpolated.iter().all(|c| direct.contains(c)),
                "k = {re} + {im}i, level {l}: {interpolated:?} not within {direct:?}"
            );
            fewer += usize::from(interpolated.len() < direct.len());
        }
    }
    assert!(
        fewer > 0,
        "the interpolated build's rule took fewer classes on no level"
    );
    // Level 3 at k = 40, 10⁻⁴ (k a = 4.3): the near classes on RCR, so the level is mixed.
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let op = operator::<f64>(
        k,
        ChargeKind::Complex,
        1,
        HelmholtzDiagonal::Tolerance(EPSILON),
    );
    let level3 = op.diagonal_classes(3).expect("level 3 is diagonal");
    assert!(!level3.contains(&0) && level3.len() < 34, "{level3:?}");
}

/// The form's classes at each level's tolerance (Helmholtz CH5.4b1, `DiagonalTolerance::Level`): on
/// complex k under a complex-k term the rule takes on level l the classes of `diagonal_rule_classes`
/// at the term's ε_l (without the waves' floor), a subset of those at ε on every level and fewer on
/// some damped level; for real k the same classes; a named `HelmholtzDiagonal::Tolerance` reads its
/// ε whatever is set; the operator's default `Fmm`, and the term set after the setting re-chooses.
#[test]
fn the_form_at_the_levels_tolerance() {
    // CH5.4a's signed-off candidate (CH5.1b's ramp with the field-norm part s = √3, n = √3/2).
    let term = ComplexTerm {
        norm: Some(FieldNorm {
            rate: 1.7320508,
            size: 0.8660254,
        }),
        ..CH5_1B_COMPLEX
    };
    let mut fewer = 0;
    for (re, im) in [(40.0, 0.0), (40.0, 4.0), (40.0, 12.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        let p = degrees(&k, EPSILON);
        let rule = || {
            operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Rule)
                .with_plane_wave_tolerance(Some(EPSILON))
        };
        let fmm = rule().with_level_tolerances(term_tolerances(term, &k, EPSILON));
        assert_eq!(fmm.diagonal_tolerance(), DiagonalTolerance::Fmm);
        // The term after the setting and before it give the same classes.
        let level = rule()
            .with_diagonal_tolerance(DiagonalTolerance::Level)
            .with_level_tolerances(term_tolerances(term, &k, EPSILON));
        let level_first = rule()
            .with_level_tolerances(term_tolerances(term, &k, EPSILON))
            .with_diagonal_tolerance(DiagonalTolerance::Level);
        assert_eq!(level.diagonal_tolerance(), DiagonalTolerance::Level);
        let named = || {
            operator::<f64>(
                k,
                ChargeKind::Complex,
                1,
                HelmholtzDiagonal::Tolerance(EPSILON),
            )
            .with_plane_wave_tolerance(Some(EPSILON))
            .with_level_tolerances(term_tolerances(term, &k, EPSILON))
        };
        let (named, named_level) = (
            named(),
            named().with_diagonal_tolerance(DiagonalTolerance::Level),
        );
        let k0 = k_hat(&k, 0);
        let (im_a0, abs_a0) = (3f64.sqrt() * k0.im, 3f64.sqrt() * k0.norm());
        for (l, &p_l) in p.iter().enumerate().skip(2) {
            let k_l = k_hat(&k, l);
            let epsilon_l = if im > 0.0 {
                let im_a = im_a0 * 0.5f64.powi(l as i32);
                term.tolerance(im_a, im_a0, abs_a0, EPSILON)
            } else {
                EPSILON
            };
            let build = DEFAULT_DIAGONAL_BUILD;
            let expected =
                diagonal_rule_classes::<f64>(p_l, k_l, epsilon_l, build, DEFAULT_DIAGONAL_DAMPING);
            let got = level.diagonal_classes(l).unwrap_or_default();
            let at_eps = fmm.diagonal_classes(l).unwrap_or_default();
            println!(
                "k = {re} + {im}i, level {l}, p {p_l}, ε_l {epsilon_l:.3e}: at ε {} classes, at ε_l {}",
                at_eps.len(),
                got.len()
            );
            assert_eq!(got, expected, "k = {re} + {im}i, level {l}");
            assert_eq!(level_first.diagonal_classes(l), level.diagonal_classes(l));
            assert!(got.iter().all(|c| at_eps.contains(c)), "level {l}");
            if im == 0.0 {
                assert_eq!(got, at_eps, "real k, level {l}");
            }
            assert_eq!(named_level.diagonal_classes(l), named.diagonal_classes(l));
            fewer += usize::from(got.len() < at_eps.len());
        }
    }
    assert!(fewer > 0, "no damped level took fewer classes");
}

/// The levels' tolerances under the complex-k term `term` on the tests' unit cube at k
/// (`DegreeRule::level_tolerances` of a rule with `ComplexDegrees::Scaled(term)`, as
/// `HelmholtzFmmBuilder` hands them to the operator; Helmholtz CHA.7f).
fn term_tolerances(term: ComplexTerm, k: &Wavenumber, epsilon: f64) -> Option<LevelTolerances> {
    let rule = DegreeRule {
        complex: ComplexDegrees::Scaled(term),
        ..DegreeRule::CALIBRATED
    };
    Some(rule.level_tolerances(k, &domain(), LEVELS, epsilon))
}

/// ε_l of the complex-k term on `level` of the tests' unit cube at k (ε for real k), without the
/// waves' floor: the tolerance `DiagonalTolerance::Level` tests the form's classes at.
fn level_tolerance(term: &ComplexTerm, k: &Wavenumber, level: usize, epsilon: f64) -> f64 {
    if k.im() == 0.0 {
        return epsilon;
    }
    let k0 = k_hat(k, 0);
    let (im_a0, abs_a0) = (3f64.sqrt() * k0.im, 3f64.sqrt() * k0.norm());
    term.tolerance(im_a0 * 0.5f64.powi(level as i32), im_a0, abs_a0, epsilon)
}

/// Auto's choice between the waves and the form under `DiagonalTolerance::Level` (Helmholtz CH5.4b2,
/// from CH5.4b1's self-review): with the waves at the complex-k term's ε_l (here CH5.4b2's term,
/// `CH5_4B_COMPLEX`) and the form's costs free, a level with waves in the form's range takes the form
/// with the bound's classes at its resolving degree p_w and at ε_l where any class passes there, and
/// keeps the waves where none does; under `Fmm` the same with the classes at ε. The degrees and the
/// waves are the same under both. Real k is the same under both; some damped level takes fewer
/// classes under `Level`, and some keeps its waves there that takes the form under `Fmm`.
#[test]
fn the_time_rule_at_the_levels_tolerance() {
    let term = CH5_4B_COMPLEX;
    let (mut fewer, mut switched, mut checked) = (0, 0, 0);
    for (re, im) in [(40.0, 0.0), (40.0, 4.0), (40.0, 12.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        let p = degrees(&k, EPSILON);
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let auto = |diagonal: HelmholtzDiagonal, tolerance: DiagonalTolerance| {
            HelmholtzOperator::<f64>::new(k, densities, &domain(), &p, false, 64)
                .unwrap()
                .with_plane_wave_tolerance(Some(EPSILON))
                .with_m2l_plane_wave_min_degree(Some(0))
                .with_m2l(HelmholtzM2l::Auto, 0)
                .with_diagonal_costs(Some(FREE))
                .with_diagonal_tolerance(tolerance)
                .with_level_tolerances(term_tolerances(term, &k, EPSILON))
                .with_diagonal(diagonal)
        };
        let off = auto(HelmholtzDiagonal::Off, DiagonalTolerance::Level);
        let fmm = auto(HelmholtzDiagonal::Auto, DiagonalTolerance::Fmm);
        let level = auto(HelmholtzDiagonal::Auto, DiagonalTolerance::Level);
        for l in 2..LEVELS {
            let k_l = k_hat(&k, l);
            let p_w = off.degree(l);
            assert_eq!(fmm.degree(l), p_w, "{re} + {im}i, level {l}");
            assert_eq!(level.degree(l), p_w, "{re} + {im}i, level {l}");
            if off.m2l_on(l) != HelmholtzM2l::PlaneWave || !diagonal_auto_in_range(k_l) {
                continue;
            }
            checked += 1;
            let classes = |epsilon| {
                diagonal_rule_classes::<f64>(
                    p_w,
                    k_l,
                    epsilon,
                    DEFAULT_DIAGONAL_BUILD,
                    DEFAULT_DIAGONAL_DAMPING,
                )
            };
            let epsilon_l = level_tolerance(&term, &k, l, EPSILON);
            let (at_eps, at_level) = (classes(EPSILON), classes(epsilon_l));
            println!(
                "k = {re} + {im}i, level {l}, p_w {p_w}, ε_l {epsilon_l:.3e}: at ε {} classes, at ε_l {}",
                at_eps.len(),
                at_level.len()
            );
            for (name, op, expected) in [("fmm", &fmm, &at_eps), ("level", &level, &at_level)] {
                if expected.is_empty() {
                    assert_eq!(op.m2l_on(l), HelmholtzM2l::PlaneWave, "{name}, level {l}");
                    assert!(op.diagonal_classes(l).is_none(), "{name}, level {l}");
                } else {
                    assert_eq!(op.m2l_on(l), HelmholtzM2l::Rotation, "{name}, level {l}");
                    assert_eq!(
                        op.diagonal_classes(l).as_ref(),
                        Some(expected),
                        "{name}, level {l}"
                    );
                }
            }
            assert!(at_level.iter().all(|c| at_eps.contains(c)), "level {l}");
            if im == 0.0 {
                assert_eq!(at_level, at_eps, "real k, level {l}");
            }
            fewer += usize::from(at_level.len() < at_eps.len());
            // A level the form takes at ε that keeps its waves at ε_l (40 + 12i, level 3).
            switched += usize::from(!at_eps.is_empty() && at_level.is_empty());
        }
    }
    assert!(checked > 0, "no level with waves in the form's range");
    assert!(fewer > 0, "no damped level took fewer classes");
    assert!(switched > 0, "no damped level kept its waves under Level");
}

/// The form in f32 under `DiagonalTolerance::Level` (Helmholtz CH5.4b2, from CH5.4b1's self-review):
/// D3's floor (`DIAGONAL_F32_MIN_TOLERANCE`) reads the level's ε_l, so at an FMM ε at or above the floor
/// a damped level whose ε_l lies below it takes no form in f32 (its pairs on RCR), and one whose ε_l
/// does not takes the classes at ε_l; in f64 the classes at ε_l on every level.
#[test]
fn the_form_in_f32_at_the_levels_tolerance() {
    let term = CH5_4B_COMPLEX;
    let epsilon = 4.0 * DIAGONAL_F32_MIN_TOLERANCE;
    let (mut below, mut above) = (0, 0);
    for (re, im) in [(40.0, 0.0), (40.0, 1.0), (40.0, 4.0), (40.0, 12.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        let p = degrees(&k, epsilon);
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let rule = |tolerance: DiagonalTolerance| {
            HelmholtzOperator::<f32>::new(k, densities, &domain(), &p, false, 64)
                .unwrap()
                .with_m2l(HelmholtzM2l::Rotation, 0)
                .with_plane_wave_tolerance(Some(epsilon))
                .with_diagonal_tolerance(tolerance)
                .with_level_tolerances(term_tolerances(term, &k, epsilon))
                .with_diagonal(HelmholtzDiagonal::Rule)
        };
        let (fmm, level) = (rule(DiagonalTolerance::Fmm), rule(DiagonalTolerance::Level));
        for (l, &p_l) in p.iter().enumerate().skip(2) {
            let k_l = k_hat(&k, l);
            let epsilon_l = level_tolerance(&term, &k, l, epsilon);
            let expected = |e| {
                diagonal_rule_classes::<f32>(
                    p_l,
                    k_l,
                    e,
                    DEFAULT_DIAGONAL_BUILD,
                    DEFAULT_DIAGONAL_DAMPING,
                )
            };
            assert_eq!(
                fmm.diagonal_classes(l).unwrap_or_default(),
                expected(epsilon),
                "{re} + {im}i, level {l}"
            );
            let got = level.diagonal_classes(l).unwrap_or_default();
            assert_eq!(got, expected(epsilon_l), "{re} + {im}i, level {l}");
            if epsilon_l < DIAGONAL_F32_MIN_TOLERANCE {
                assert!(got.is_empty(), "{re} + {im}i, level {l}: ε_l {epsilon_l:e}");
                below += usize::from(!expected(epsilon).is_empty());
            } else {
                above += usize::from(!got.is_empty());
            }
        }
    }
    // Some level loses the form in f32 under `Level` alone, and some keeps it.
    assert!(
        below > 0,
        "no damped level below the floor that had the form at ε"
    );
    assert!(above > 0, "no level with the form at ε_l in f32");
}

/// The bound's damping factor (Helmholtz CH5.1c2): under `DampingFactor::RADII` the rule takes the
/// classes of `class_bounds_damped` at that factor, a superset of S6's on every level and more on some
/// damped level; for real k the same classes; in f32 S6's whatever is named; the operator's default
/// S6's.
#[test]
fn the_damping_factor_of_the_rule() {
    let mut more = 0;
    for (re, im) in [(40.0, 0.0), (40.0, 4.0), (40.0, 12.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        let p = degrees(&k, EPSILON);
        for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
            let named = || {
                operator::<f64>(
                    k,
                    ChargeKind::Complex,
                    1,
                    HelmholtzDiagonal::Tolerance(EPSILON),
                )
                .with_diagonal_build(build)
            };
            let s6 = named();
            assert_eq!(s6.diagonal_damping(), DEFAULT_DIAGONAL_DAMPING);
            assert_eq!(DEFAULT_DIAGONAL_DAMPING, DampingFactor::S6);
            let radii = named().with_diagonal_damping(DampingFactor::RADII);
            assert_eq!(radii.diagonal_damping(), DampingFactor::RADII);
            for (l, &p_l) in p.iter().enumerate().skip(2) {
                let k_l = k_hat(&k, l);
                let expected: Vec<usize> = class_bounds_damped(
                    p_l,
                    k_l,
                    build.bound_constants(false),
                    DampingFactor::RADII,
                )
                .iter()
                .enumerate()
                .filter(|&(_, &e)| e <= THETA * EPSILON)
                .map(|(c, _)| c)
                .collect();
                assert_eq!(
                    diagonal_rule_classes::<f64>(p_l, k_l, EPSILON, build, DampingFactor::RADII),
                    expected
                );
                let got = radii.diagonal_classes(l).unwrap_or_default();
                let before = s6.diagonal_classes(l).unwrap_or_default();
                println!(
                    "k = {re} + {im}i, {build:?}, level {l}, p {p_l}: S6 {} classes, radii {}",
                    before.len(),
                    got.len()
                );
                assert_eq!(got, expected, "{build:?}, level {l}");
                assert!(before.iter().all(|c| got.contains(c)), "level {l}");
                if im == 0.0 {
                    assert_eq!(got, before, "real k, level {l}");
                }
                more += usize::from(got.len() > before.len());
                // f32 reads S6's factor whatever is named (decision D3).
                for f32_eps in [1e-3, 1e-4] {
                    assert_eq!(
                        diagonal_rule_classes::<f32>(
                            p_l,
                            k_l,
                            f32_eps,
                            build,
                            DampingFactor::RADII
                        ),
                        diagonal_rule_classes::<f32>(p_l, k_l, f32_eps, build, DampingFactor::S6),
                    );
                }
            }
        }
    }
    assert!(
        more > 0,
        "the factor of the radii took more classes on no level"
    );
}

/// Strong damping (Helmholtz CH5.5, the H5 gate's G1): at kD = 30 + 1000i on the unit cube (level 2:
/// k̂ = 3.75 + 125i) the rule under S6's factor takes no class on any level at any of D1's
/// tolerances, by either build, and the operator holds no level of the form; before CH5.5 the bound
/// underflowed to its floor on level 2's 25 classes with Im k̂|t| > 745 and the rule took them (NaN
/// in the FMM). Under the factor of the radii the far classes pass, by finite bounds.
#[test]
fn the_rule_at_strong_damping() {
    let k = Wavenumber::new(30.0, 1000.0).unwrap();
    let p = degrees(&k, EPSILON);
    assert_eq!(k_hat(&k, 2), Complex::new(3.75, 125.0));
    for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
        for (l, &p_l) in p.iter().enumerate().skip(2) {
            let k_l = k_hat(&k, l);
            for epsilon in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
                let s6 = diagonal_rule_classes::<f64>(p_l, k_l, epsilon, build, DampingFactor::S6);
                assert!(s6.is_empty(), "{build:?}, level {l}, ε {epsilon}: {s6:?}");
                let radii =
                    diagonal_rule_classes::<f64>(p_l, k_l, epsilon, build, DampingFactor::RADII);
                assert!(
                    l != 2 || radii.contains(&(classes().len() - 1)),
                    "{build:?}, level {l}, ε {epsilon}: {radii:?}"
                );
            }
            let bounds =
                class_bounds_damped(p_l, k_l, build.bound_constants(false), DampingFactor::RADII);
            assert!(
                bounds.iter().all(|e| e.is_finite()),
                "level {l}: {bounds:?}"
            );
        }
        let op = operator::<f64>(
            k,
            ChargeKind::Complex,
            1,
            HelmholtzDiagonal::Tolerance(EPSILON),
        )
        .with_diagonal_build(build);
        for l in 0..LEVELS {
            assert!(
                op.diagonal_classes(l).is_none_or(|c| c.is_empty()),
                "{build:?}, level {l}: {:?}",
                op.diagonal_classes(l)
            );
        }
    }
}

#[test]
fn no_level_where_the_rule_does_not_apply() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let none = |op: &HelmholtzOperator<f64>| (0..LEVELS).all(|l| op.diagonal_classes(l).is_none());
    // Off (the default) and the rule without a tolerance.
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let default =
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees(&k, EPSILON), false, 64)
            .unwrap();
    assert_eq!(default.diagonal(), HelmholtzDiagonal::Off);
    // The default build (Helmholtz CH4.2c2's sign-off).
    assert_eq!(default.diagonal_build(), DEFAULT_DIAGONAL_BUILD);
    assert_eq!(DEFAULT_DIAGONAL_BUILD, TransferBuild::Interpolated);
    assert!(none(&default));
    let rule = operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Rule);
    assert!(none(&rule));
    // The rule with the FMM's tolerance is the named tolerance's.
    let rule = rule.with_plane_wave_tolerance(Some(EPSILON));
    let named = operator::<f64>(
        k,
        ChargeKind::Complex,
        1,
        HelmholtzDiagonal::Tolerance(EPSILON),
    );
    for l in 0..LEVELS {
        assert_eq!(rule.diagonal_classes(l), named.diagonal_classes(l));
    }
    // Levels with class tables are not RCR's (Classes: 16 matrices a level, Dense's check
    // at a fraction of its build in debug); a level without them is.
    let p4 = degrees(&k, EPSILON)[4];
    let one_level = Classes::<f64>::level_bytes(p4) + CubeTransforms::<f64>::bytes_for(p4);
    let classes = named.with_m2l(HelmholtzM2l::Classes, one_level);
    assert_eq!(classes.m2l_on(4), HelmholtzM2l::Classes);
    assert!(classes.diagonal_classes(4).is_none());
    assert_eq!(classes.m2l_on(3), HelmholtzM2l::Rotation);
    assert!(classes.diagonal_classes(3).is_some());
    // f32 below D3's 10⁻⁴; at 10⁻³ the f32 bound's classes.
    let below = operator::<f32>(
        k,
        ChargeKind::Complex,
        1,
        HelmholtzDiagonal::Tolerance(DIAGONAL_F32_MIN_TOLERANCE / 2.0),
    );
    assert!((0..LEVELS).all(|l| below.diagonal_classes(l).is_none()));
    for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
        assert!(
            diagonal_rule_classes::<f32>(20, k_hat(&k, 2), 5e-5, build, DampingFactor::S6)
                .is_empty()
        );
    }
    let f32_op = operator::<f32>(
        k,
        ChargeKind::Complex,
        1,
        HelmholtzDiagonal::Tolerance(1e-3),
    );
    let p = degrees(&k, EPSILON);
    for (l, &p_l) in p.iter().enumerate().skip(2) {
        let expected: Vec<usize> = class_bounds(p_l, k_hat(&k, l), BoundConstants::F32)
            .iter()
            .enumerate()
            .filter(|&(_, &e)| e <= THETA * 1e-3)
            .map(|(c, _)| c)
            .collect();
        assert_eq!(f32_op.diagonal_classes(l).unwrap_or_default(), expected);
        // f32 tables are the f64 tables rounded: F32's constants by either build.
        assert_eq!(
            diagonal_rule_classes::<f32>(
                p_l,
                k_hat(&k, l),
                1e-3,
                TransferBuild::Interpolated,
                DampingFactor::S6
            ),
            expected
        );
    }
}

/// Costs under which the diagonal form beats every other M2L wherever a class passes (the
/// waves cost more per box than any level's RCR pairs).
const FREE: DiagonalCosts = DiagonalCosts {
    s2f: [0.0, 0.0],
    f2r: [0.0, 0.0],
    pair: [0.0, 0.0],
    rotation: [1.0, 1.0],
    plane_wave: [1e12, 1e12],
};

/// Costs under which it never does.
const DEAR: DiagonalCosts = DiagonalCosts {
    pair: [1e9, 1e9],
    plane_wave: [0.0, 0.0],
    ..FREE
};

/// The time rule (Helmholtz CH4.3b1) on the RCR levels: `HelmholtzDiagonal::Auto` at the FMM's
/// tolerance takes a level of `Rule`'s with its classes where `diagonal_beats_rcr` of the
/// costs and the level's shape (the uniform level's without shapes), and none elsewhere; the
/// budget's fallback first; none in f32 below 10⁻⁴.
#[test]
fn the_time_rule_on_the_rcr_levels() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let p = degrees(&k, EPSILON);
    let with = |costs: Option<DiagonalCosts>, shapes: Option<Vec<DiagonalShape>>| {
        operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Auto)
            .with_plane_wave_tolerance(Some(EPSILON))
            .with_diagonal_costs(costs)
            .with_diagonal_shapes(shapes)
    };
    let rule = operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Rule)
        .with_plane_wave_tolerance(Some(EPSILON));
    // Without a tolerance, none.
    let untold = operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Auto);
    assert!((0..LEVELS).all(|l| untold.diagonal_classes(l).is_none()));
    // The ISA's costs on the uniform level, by the model.
    let auto = with(None, None);
    assert_eq!(auto.diagonal(), HelmholtzDiagonal::Auto);
    assert!(auto.diagonal_shapes().is_none());
    let costs = auto.diagonal_costs();
    let mut some = false;
    for (l, &p_l) in p.iter().enumerate().skip(2) {
        let classes = rule.diagonal_classes(l).unwrap_or_default();
        let takes = diagonal_beats_rcr(&costs, p_l, &DiagonalShape::uniform(), &classes);
        println!("level {l}, p {p_l}: classes {classes:?}, by time {takes}");
        assert_eq!(
            auto.diagonal_classes(l),
            takes.then(|| classes.clone()),
            "level {l}"
        );
        some |= takes;
    }
    assert!(some, "the time rule takes some level of the cube at k = 40");
    // Named costs: free, every level of the rule's; dear, none.
    let free = with(Some(FREE), None);
    let dear = with(Some(DEAR), None);
    assert_eq!(free.diagonal_costs(), FREE);
    for l in 0..LEVELS {
        assert_eq!(
            free.diagonal_classes(l),
            rule.diagonal_classes(l),
            "level {l}"
        );
        assert!(dear.diagonal_classes(l).is_none(), "level {l}");
    }
    // The shapes: a level without V pairs takes nothing even at free costs; the others follow
    // their shapes.
    let mut shapes = vec![DiagonalShape::uniform(); LEVELS];
    shapes[3] = DiagonalShape::default();
    let shaped = with(Some(FREE), Some(shapes.clone()));
    assert_eq!(shaped.diagonal_shapes(), Some(&shapes[..]));
    assert!(shaped.diagonal_classes(3).is_none());
    assert_eq!(shaped.diagonal_classes(2), rule.diagonal_classes(2));
    // A level whose pairs all lie in classes the bound leaves on RCR: the conversions buy
    // nothing.
    let level3 = rule.diagonal_classes(3).expect("level 3 is diagonal");
    let failing = (0..34)
        .find(|c| !level3.contains(c))
        .expect("level 3 is mixed");
    let mut only_rcr = DiagonalShape {
        targets: 8,
        ..DiagonalShape::default()
    };
    only_rcr.class_pairs[failing] = 100;
    shapes[3] = only_rcr;
    let cheap = DiagonalCosts {
        s2f: [1.0, 0.0],
        ..FREE
    };
    assert!(
        with(Some(cheap), Some(shapes))
            .diagonal_classes(3)
            .is_none()
    );
    // The budget's fallback first.
    let tight = with(Some(FREE), None)
        .with_diagonal_sources(Some(vec![0, 0, 64, 512, 4096]))
        .with_diagonal_budget(Some(64 << 10));
    assert!(tight.diagonal_classes(2).is_none());
    // f32 below D3's 10⁻⁴.
    let below = operator::<f32>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Auto)
        .with_plane_wave_tolerance(Some(DIAGONAL_F32_MIN_TOLERANCE / 2.0))
        .with_diagonal_costs(Some(FREE));
    assert!((0..LEVELS).all(|l| below.diagonal_classes(l).is_none()));
}

/// Costs under which RCR beats the form, and the form the waves (the form's pair dear, the
/// waves dearer per box than any level's pairs at the pair's cost).
const RCR_FREE: DiagonalCosts = DiagonalCosts {
    pair: [1e9, 1e9],
    rotation: [0.0, 0.0],
    ..FREE
};

/// The time rule against the exponential M2L (Helmholtz CH4.3b1, CH4.3b2a): under Auto with
/// waves from every degree, `HelmholtzDiagonal::Auto` takes a level with waves in its range from
/// them where the form beats them, then runs the cheaper of the form and RCR
/// (`wave_level_choice`), at the level's resolving degree p_w, which it keeps whatever M2L runs
/// (the defaults' degrees and translation degrees on every level, so matched accuracy), with the
/// bound's classes at p_w; where no class passes at p_w or the form's scratch does not fit the
/// budget, the waves (RCR never against the waves alone); below k a = 2.8
/// (`DIAGONAL_AUTO_MIN_KA`, where the rule on an RCR level takes it) the waves. The FMM's calibrated degrees: at S7's per-pair
/// degrees no class passes at 10⁻⁷ (p = 40 at k a = 8.7).
#[test]
fn the_time_rule_against_the_waves() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let mut raised = false;
    let mut below = false;
    for epsilon in [EPSILON, 1e-7, 1e-8] {
        let p: Vec<usize> = (0..LEVELS)
            .map(|l| match l {
                0 | 1 => 0,
                _ => degree(&k, 3f64.sqrt() * radius(l, &domain()), epsilon),
            })
            .collect();
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let base = |diagonal: HelmholtzDiagonal, costs: DiagonalCosts| {
            HelmholtzOperator::<f64>::new(k, densities, &domain(), &p, false, 64)
                .unwrap()
                .with_plane_wave_tolerance(Some(epsilon))
                .with_m2l_plane_wave_min_degree(Some(0))
                .with_m2l(HelmholtzM2l::Auto, 0)
                .with_diagonal_costs(Some(costs))
                .with_diagonal(diagonal)
        };
        let off = base(HelmholtzDiagonal::Off, FREE);
        let rule = base(HelmholtzDiagonal::Rule, FREE);
        let free = base(HelmholtzDiagonal::Auto, FREE);
        let rcr = base(HelmholtzDiagonal::Auto, RCR_FREE);
        let dear = base(HelmholtzDiagonal::Auto, DEAR);
        // The scratch budget's fallback first: a level whose form would not fit keeps its
        // waves (not RCR, although RCR is the cheaper at these costs).
        let tight = base(HelmholtzDiagonal::Auto, FREE)
            .with_diagonal_sources(Some(vec![0, 0, 64, 512, 4096]))
            .with_diagonal_budget(Some(64 << 10));
        let mut taken = 0;
        for (l, &p_l) in p.iter().enumerate().skip(2) {
            let waves = off.m2l_on(l) == HelmholtzM2l::PlaneWave;
            let p_w = off.degree(l);
            let classes = diagonal_rule_classes::<f64>(
                p_w,
                k_hat(&k, l),
                epsilon,
                DEFAULT_DIAGONAL_BUILD,
                DEFAULT_DIAGONAL_DAMPING,
            );
            println!(
                "ε {epsilon:e}, level {l}, p {p_l} (run {p_w}): waves {waves}, classes at p_w \
                 {classes:?}"
            );
            // Every setting keeps the defaults' degrees: the level's M2L alone changes.
            for (name, op) in [
                ("rule", &rule),
                ("free", &free),
                ("rcr", &rcr),
                ("dear", &dear),
                ("tight", &tight),
            ] {
                assert_eq!(op.degree(l), p_w, "{name}, level {l}");
                assert_eq!(
                    op.translation_degree(l),
                    off.translation_degree(l),
                    "{name}, level {l}"
                );
            }
            // Rule keeps the waves: the form only on RCR levels.
            assert_eq!(rule.m2l_on(l), off.m2l_on(l), "level {l}");
            // Dear costs (the waves free): Off's levels.
            assert_eq!(dear.m2l_on(l), off.m2l_on(l), "level {l}");
            assert!(dear.diagonal_classes(l).is_none() || !waves, "level {l}");
            let in_range = diagonal_auto_in_range(k_hat(&k, l));
            let classes_at_p = diagonal_rule_classes::<f64>(
                p_l,
                k_hat(&k, l),
                epsilon,
                DEFAULT_DIAGONAL_BUILD,
                DEFAULT_DIAGONAL_DAMPING,
            );
            below |= !in_range && !classes_at_p.is_empty();
            if !waves {
                // An RCR or Batched level: the time rule on the RCR levels
                // (`the_time_rule_on_the_rcr_levels`).
                assert_eq!(free.m2l_on(l), off.m2l_on(l), "level {l}");
                assert_eq!(rcr.m2l_on(l), off.m2l_on(l), "level {l}");
            } else if !in_range {
                // Below S6's range (k a < 2.8): the time rule leaves the waves, the rule on an
                // RCR level takes the form.
                for op in [&free, &rcr, &tight] {
                    assert_eq!(op.m2l_on(l), HelmholtzM2l::PlaneWave, "level {l}");
                    assert!(op.diagonal_classes(l).is_none(), "level {l}");
                }
                if !classes_at_p.is_empty() {
                    let rotation = |diagonal| {
                        HelmholtzOperator::<f64>::new(k, densities, &domain(), &p, false, 64)
                            .unwrap()
                            .with_plane_wave_tolerance(Some(epsilon))
                            .with_m2l(HelmholtzM2l::Rotation, 0)
                            .with_diagonal_costs(Some(FREE))
                            .with_diagonal(diagonal)
                    };
                    assert_eq!(
                        rotation(HelmholtzDiagonal::Rule).diagonal_classes(l),
                        Some(classes_at_p.clone()),
                        "level {l}"
                    );
                    assert!(
                        rotation(HelmholtzDiagonal::Auto)
                            .diagonal_classes(l)
                            .is_none(),
                        "level {l}"
                    );
                }
            } else if classes.is_empty() {
                // No class at p_w: the waves, whatever RCR costs.
                for op in [&free, &rcr, &tight] {
                    assert_eq!(op.m2l_on(l), HelmholtzM2l::PlaneWave, "level {l}");
                    assert!(op.diagonal_classes(l).is_none(), "level {l}");
                }
            } else {
                // Free form: the form with the bound's classes at p_w.
                assert_eq!(free.m2l_on(l), HelmholtzM2l::Rotation, "level {l}");
                assert_eq!(free.diagonal_classes(l), Some(classes.clone()), "level {l}");
                taken += 1;
                raised |= p_w > p_l;
                // Free RCR: the form beats the waves, RCR the form.
                assert_eq!(rcr.m2l_on(l), HelmholtzM2l::Rotation, "level {l}");
                assert!(rcr.diagonal_classes(l).is_none(), "level {l}");
                // The tight budget: the waves.
                assert_eq!(tight.m2l_on(l), HelmholtzM2l::PlaneWave, "level {l}");
                assert!(tight.diagonal_classes(l).is_none(), "level {l}");
            }
        }
        assert!(
            taken > 0,
            "ε {epsilon:e}: some level with waves passes the bound"
        );
    }
    assert!(
        raised,
        "some level taken from the waves ran the form at the raised degree"
    );
    assert!(below, "some level below k a = 2.8 passes the bound");
}

/// The whole-level fallback: a level whose scratch at the agreed sources does not fit the
/// budget runs RCR; no sources (count 0) no tables.
#[test]
fn the_budget_falls_back_to_rcr_by_whole_levels() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let with = |budget: Option<usize>, sources: Option<Vec<usize>>| {
        operator::<f64>(
            k,
            ChargeKind::Complex,
            2,
            HelmholtzDiagonal::Tolerance(EPSILON),
        )
        .with_diagonal_sources(sources)
        .with_diagonal_budget(budget)
    };
    let unbounded = with(None, None);
    assert!(unbounded.diagonal_classes(2).is_some());
    // 64 sources at level 2: fits a generous budget, not a small one.
    let sources = vec![0, 0, 64, 512, 4096];
    let fits = with(Some(1 << 30), Some(sources.clone()));
    assert_eq!(fits.diagonal_classes(2), unbounded.diagonal_classes(2));
    let tight = with(Some(64 << 10), Some(sources));
    assert!(tight.diagonal_classes(2).is_none());
    // No V source on any rank: no tables.
    let empty = with(Some(1 << 30), Some(vec![0; LEVELS]));
    assert!((0..LEVELS).all(|l| empty.diagonal_classes(l).is_none()));
    assert_eq!(empty.diagonal_bytes(), 0);
    assert!(fits.diagonal_bytes() > 0);
}

/// The conversions once per node (Helmholtz CH8.0c1; `with_diagonal_tables_budget`): at a rank's
/// budget that holds level 2's scratch without its conversions, at the floor of accumulators, the level
/// takes the form only where the conversions are counted once per node and fit that budget.
#[test]
fn the_conversions_once_per_node() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let m = 2;
    let sources = vec![0, 0, 64, 512, 4096];
    let with = |budget: Option<usize>, tables: Option<usize>| {
        operator::<f64>(
            k,
            ChargeKind::Complex,
            m,
            HelmholtzDiagonal::Tolerance(EPSILON),
        )
        .with_diagonal_sources(Some(sources.clone()))
        .with_diagonal_budget(budget)
        .with_diagonal_tables_budget(tables)
    };
    let unbounded = with(None, None);
    let classes = unbounded.diagonal_classes(2);
    assert!(classes.is_some());
    let p = unbounded.degree(2);
    // The rank's part at the floor: the threads', the sources' signatures and BLOCK_BOXES
    // accumulators, without the conversions.
    let shape =
        scratch_shape_without_tables::<f64>(p, 64 * m, BLOCK_BOXES * m, 1, usize::MAX).unwrap();
    let samples = (2 * p + 1) * azimuth_count(p);
    let rank = shape.threads + shape.sources + Signatures::<f64>::bytes_for(samples, BLOCK_BOXES);
    let tables = Conversions::<f64>::bytes_for(p);
    assert_eq!(shape.tables, 0);
    // Per rank the conversions count in the rank's budget: the level falls back.
    assert!(with(Some(rank), None).diagonal_classes(2).is_none());
    assert_eq!(
        with(Some(rank + tables), None).diagonal_classes(2),
        classes,
        "with the conversions in the rank's budget it fits"
    );
    // Once per node: the conversions against the node's bytes, the rest against the rank's.
    assert_eq!(with(Some(rank), Some(tables)).diagonal_classes(2), classes);
    assert!(
        with(Some(rank), Some(tables - 1))
            .diagonal_classes(2)
            .is_none()
    );
    assert!(
        with(Some(rank - 1), Some(usize::MAX))
            .diagonal_classes(2)
            .is_none()
    );
    // No rank's budget: no bound, whatever the node's.
    assert_eq!(with(None, Some(0)).diagonal_classes(2), classes);
    assert_eq!(with(None, Some(0)).diagonal_tables_budget(), Some(0));
}

/// The source signatures once per node too (Helmholtz CH8.0c2a): with the node's union of the
/// level's sources given, the conversions and the union's signatures count against the node's bytes
/// together, and the rank's part holds no source signature, only the threads' scratch and the floor
/// of accumulators; exact sizes, one byte short of each bound fails.
#[test]
fn the_signatures_once_per_node() {
    let k = Wavenumber::new(40.0, 0.0).unwrap();
    let m = 2;
    let sources = vec![0, 0, 64, 512, 4096];
    // The node's union: larger than a rank's count, smaller than the ranks' sum.
    let union = vec![0, 0, 96, 512, 4096];
    let with = |budget: Option<usize>, tables: Option<usize>, node: Option<Vec<usize>>| {
        operator::<f64>(
            k,
            ChargeKind::Complex,
            m,
            HelmholtzDiagonal::Tolerance(EPSILON),
        )
        .with_diagonal_sources(Some(sources.clone()))
        .with_diagonal_budget(budget)
        .with_diagonal_tables_budget(tables)
        .with_diagonal_node_sources(node)
    };
    let unbounded = with(None, None, None);
    let classes = unbounded.diagonal_classes(2);
    assert!(classes.is_some());
    let p = unbounded.degree(2);
    let samples = (2 * p + 1) * azimuth_count(p);
    // The rank's part: the threads' scratch and BLOCK_BOXES accumulators, no source signature.
    let shape = scratch_shape_without_tables::<f64>(p, 0, BLOCK_BOXES * m, 1, usize::MAX).unwrap();
    assert_eq!((shape.tables, shape.sources), (0, 0));
    let rank = shape.threads + Signatures::<f64>::bytes_for(samples, BLOCK_BOXES);
    // The node's part: the conversions and the union's signatures.
    let node = Conversions::<f64>::bytes_for(p) + Signatures::<f64>::bytes_for(samples, 96 * m);
    let at = |budget, tables| with(Some(budget), Some(tables), Some(union.clone()));
    assert_eq!(at(rank, node).diagonal_classes(2), classes);
    assert!(at(rank, node - 1).diagonal_classes(2).is_none());
    assert!(at(rank - 1, node).diagonal_classes(2).is_none());
    assert_eq!(at(rank, node).diagonal_node_sources(), Some(&union[..]));
    // Without the union the rank's part holds its own sources' signatures (CH8.0c1's rule): the
    // same budgets send the level to RCR.
    assert!(
        with(Some(rank), Some(node), None)
            .diagonal_classes(2)
            .is_none()
    );
    // Without a tables budget the union is not read (the conversions in the rank's scratch).
    let own = scratch_shape::<f64>(p, 64 * m, BLOCK_BOXES * m, 1, usize::MAX).unwrap();
    let floor =
        own.tables + own.threads + own.sources + Signatures::<f64>::bytes_for(samples, BLOCK_BOXES);
    assert_eq!(
        with(Some(floor), None, Some(union.clone())).diagonal_classes(2),
        classes
    );
    assert!(
        with(Some(floor - 1), None, Some(union.clone()))
            .diagonal_classes(2)
            .is_none()
    );
}

#[test]
fn the_chunk_width() {
    assert_eq!(diagonal_chunk_targets(1000, 1), BLOCK_BOXES);
    assert_eq!(diagonal_chunk_targets(64, 72), 1);
    assert_eq!(diagonal_chunk_targets(64, 32), 2);
    assert_eq!(diagonal_chunk_targets(10_000, 8), BLOCK_BOXES);
}

/// A source and a target on `level` whose offset is the V-list offset d.
fn pair(level: usize, d: usize) -> (MortonKey, MortonKey) {
    let offset = m2l_offsets()[d];
    let target = offset.map(|x| x.max(0) as usize);
    let source: [usize; 3] = core::array::from_fn(|a| (target[a] as i64 - offset[a]) as usize);
    let key = |i: [usize; 3]| morton::from_index_and_level(i, level);
    (key(source), key(target))
}

/// n points inside `key`, away from its faces by a tenth of its half-width.
fn points_in(key: MortonKey, n: usize, rng: &mut SplitMix64) -> Vec<[f64; 3]> {
    let domain = domain();
    let (c, r) = (
        geometry::centre(key, &domain),
        radius(morton::level(key) as usize, &domain),
    );
    (0..n)
        .map(|_| core::array::from_fn(|i| c[i] + 0.9 * r * rng.signed()))
        .collect()
}

/// A leaf's source chunk of m charge vectors of `kind` at `points`.
fn source_chunk(
    d: &Densities,
    kind: ChargeKind,
    m: usize,
    leaf: MortonKey,
    points: &[[f64; 3]],
    rng: &mut SplitMix64,
) -> Vec<f64> {
    let n = points.len();
    let planes: Vec<[Vec<f64>; 2]> = (0..m)
        .map(|_| {
            let re = (0..n).map(|_| rng.signed()).collect();
            let im = match kind {
                ChargeKind::Real => vec![0.0; n],
                ChargeKind::Complex => (0..n).map(|_| rng.signed()).collect(),
            };
            [re, im]
        })
        .collect();
    let q: Vec<Charges<'_, f64>> = planes
        .iter()
        .map(|[re, im]| match kind {
            ChargeKind::Real => Charges::Real(re),
            ChargeKind::Complex => Charges::Complex { re, im },
        })
        .collect();
    let mut chunk = vec![0.0; n * d.source_point_size()];
    for (u, &x) in chunk.as_chunks_mut::<3>().0.iter_mut().zip(points) {
        *u = geometry::leaf_coordinates(x, leaf, &domain());
    }
    let indices: Vec<usize> = (0..n).collect();
    d.write_leaf_charges(&q, &indices, &mut chunk[3 * n..]);
    chunk
}

/// The pair body on every V offset of levels 2 and 3 against Rotation's: the diagonal classes within
/// 2E(l, c) in CH1.3d1's measure (relative ℓ2 of the potential at points of the target box
/// from charges in the source box), each vector, E by the constants of the transfer functions'
/// build (the interpolated build, Helmholtz CH4.2c2, on the one-vector cases); the RCR classes
/// Rotation's bits.
#[test]
fn the_pair_body_against_rotation_within_the_bound() {
    use TransferBuild::{Direct, Interpolated};
    for (level, (re, im, kind, m, build)) in [2, 3].into_iter().flat_map(|level| {
        [
            (40.0, 0.0, ChargeKind::Complex, 1, Direct),
            (40.0, 0.0, ChargeKind::Real, 2, Direct),
            (40.0, 4.0, ChargeKind::Complex, 1, Direct),
            (40.0, 0.0, ChargeKind::Complex, 1, Interpolated),
            (40.0, 4.0, ChargeKind::Complex, 1, Interpolated),
        ]
        .map(|case| (level, case))
    }) {
        let k = Wavenumber::new(re, im).unwrap();
        let densities = Densities::new(k.kind(), kind, m);
        let mut diagonal = operator::<f64>(k, kind, m, HelmholtzDiagonal::Tolerance(EPSILON))
            .with_diagonal_build(build);
        let mut rotation = operator::<f64>(k, kind, m, HelmholtzDiagonal::Off);
        let p = diagonal.degree(level);
        let bounds = class_bounds(p, k_hat(&k, level), build.bound_constants(false));
        let stored = diagonal
            .diagonal_classes(level)
            .expect("level 2 is diagonal");
        let mut rng = SplitMix64::new(11);
        let (mut worst, mut taken) = (0.0f64, 0);
        let n = 24;
        for d in 0..M2L_OFFSET_COUNT {
            let (source, target) = pair(level, d);
            let sources = points_in(source, n, &mut rng);
            let chunk = source_chunk(&densities, kind, m, source, &sources, &mut rng);
            let mut multipole = vec![0.0; rotation.multipole_size(level)];
            rotation.p2m(source, &chunk, &mut multipole);
            let (mut a, mut b) = (
                vec![0.0; rotation.local_size(level)],
                vec![0.0; rotation.local_size(level)],
            );
            diagonal.m2l(source, target, d, &multipole, &mut a);
            rotation.m2l(source, target, d, &multipole, &mut b);
            let class = class_index(m2l_offsets()[d]);
            if !stored.contains(&class) {
                assert_eq!(a, b, "an RCR class runs Rotation's body, offset {d}");
                continue;
            }
            taken += 1;
            let targets = points_in(target, n, &mut rng);
            let input: Vec<f64> = targets
                .iter()
                .flat_map(|&x| geometry::leaf_coordinates::<f64>(x, target, &domain()))
                .collect();
            let size = rotation.target_output_point_size();
            let (mut fa, mut fb) = (vec![0.0; n * size], vec![0.0; n * size]);
            rotation.l2p(target, &a, &input, &mut fa);
            rotation.l2p(target, &b, &input, &mut fb);
            // Each vector's potential, two columns (Re, Im) per vector, n values each.
            for v in 0..m {
                let column = |f: &[f64], c: usize| f[c * n..(c + 1) * n].to_vec();
                let (mut diff, mut norm) = (0.0, 0.0);
                for c in [2 * v, 2 * v + 1] {
                    for (x, y) in column(&fa, c).iter().zip(column(&fb, c)) {
                        diff += (x - y) * (x - y);
                        norm += y * y;
                    }
                }
                let error = (diff / norm).sqrt();
                let ratio = error / bounds[class];
                worst = worst.max(ratio);
                assert!(
                    ratio <= 2.0,
                    "k = {re} + {im}i, {build:?}, offset {d}, class {class}, vector {v}: {error:.2e} against E = {:.2e}",
                    bounds[class]
                );
            }
        }
        assert!(taken > 0);
        println!(
            "level {level}, k = {re} + {im}i, {kind:?}, m = {m}, {build:?}: {taken} offsets diagonal, worst {worst:.3} E"
        );
    }
}

/// `DiagonalTolerance`'s `#[default]` is the builder's `Level` (Helmholtz CHA.5a; review 2026-12-08,
/// P19), while the operator keeps its own explicit default, `Fmm`, before any setter (the user,
/// 2026-12-15: "Keep, fix `#[default]`").
#[test]
fn the_tolerance_default_is_the_builders() {
    assert_eq!(DiagonalTolerance::default(), DiagonalTolerance::Level);
    let k = Wavenumber::new(40.0, 4.0).unwrap();
    let op = operator::<f64>(k, ChargeKind::Complex, 1, HelmholtzDiagonal::Rule);
    assert_eq!(op.diagonal_tolerance(), DiagonalTolerance::Fmm);
}
