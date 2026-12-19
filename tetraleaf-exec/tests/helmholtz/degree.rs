//! The degree rules: S7's closed form (Helmholtz CH3.1a; spike S7,
//! `spikes/truncation/results/summary.md`, "Per-level degree p*") at its grid points, never
//! below p*; the calibrated default (Helmholtz CH3.3, its high-frequency branch refitted in
//! CH4.3c2 and on the worst density in CH4.3c3, one degree added after the cap in CH4.8b;
//! `tetraleaf-validate/results/helmholtz-ch3-3.md`, `helmholtz-ch4-3c2.md`, `helmholtz-ch4-3c3.md`,
//! `helmholtz-ch4-8a.md`, `helmholtz-ch4-8b.md`) never above S7's, monotone, at its fitted points
//! of both densities, CH4.3c3's rule plus its margin and CH4.8a's degrees as run; CH3.3's,
//! CH4.3c2's and CH4.3c3's rules kept (CH4.3c3's never above its cap's); and `Degrees::resolve`.
//! Exact integers.

use tetraleaf_exec::geometry::{Domain, radius};
use tetraleaf_exec::helmholtz::rules::{
    CH2_3D1_YUKAWA, CH2_3D2_YUKAWA, CH2_3H_COMPLEX, CH2_3I_SPARSE, CH2_3K_SPARSE, CH5_1B_COMPLEX,
    CH5_4B_COMPLEX, degree, s7_degree,
};
use tetraleaf_exec::helmholtz::{
    ComplexDegrees, ComplexTerm, DegreeError, DegreeRule, Degrees, FieldNorm, PotentialDegrees,
    SparseLeaves, TreeShape, Wavenumber, WavenumberKind, YukawaTerm,
};
use tetraleaf_octree::PhysicalBox;

const EPSILONS: [f64; 8] = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10];

/// Rows of S7's real-k table at k a = 2^j: (k a, [(p*, closed form) per ε]).
const ROWS: [(f64, [(usize, usize); 8]); 7] = [
    (
        1.0,
        [
            (12, 16),
            (17, 22),
            (23, 28),
            (29, 34),
            (35, 40),
            (42, 46),
            (49, 52),
            (54, 58),
        ],
    ),
    (
        4.0,
        [
            (11, 16),
            (15, 22),
            (20, 28),
            (26, 34),
            (31, 40),
            (38, 46),
            (44, 52),
            (50, 58),
        ],
    ),
    (
        16.0,
        [
            (24, 26),
            (26, 28),
            (28, 29),
            (30, 34),
            (33, 40),
            (38, 46),
            (44, 52),
            (50, 58),
        ],
    ),
    (
        32.0,
        [
            (41, 44),
            (44, 46),
            (46, 49),
            (49, 51),
            (51, 53),
            (53, 55),
            (55, 56),
            (57, 58),
        ],
    ),
    (
        64.0,
        [
            (75, 79),
            (79, 82),
            (82, 85),
            (85, 88),
            (88, 90),
            (90, 92),
            (93, 95),
            (95, 97),
        ],
    ),
    (
        128.0,
        [
            (141, 147),
            (146, 151),
            (150, 154),
            (153, 158),
            (157, 161),
            (161, 164),
            (164, 167),
            (167, 169),
        ],
    ),
    (
        256.0,
        [
            (272, 280),
            (278, 284),
            (284, 289),
            (288, 293),
            (293, 297),
            (297, 301),
            (300, 304),
            (304, 308),
        ],
    ),
];

#[test]
fn the_closed_form_at_s7_grid_points() {
    for (ka, row) in ROWS {
        let k = Wavenumber::new(ka, 0.0).unwrap();
        for (epsilon, (p_star, closed)) in EPSILONS.into_iter().zip(row) {
            let p = s7_degree(&k, 1.0, epsilon);
            assert_eq!(p, closed, "k a = {ka}, ε = {epsilon:e}");
            assert!(
                p >= p_star,
                "k a = {ka}, ε = {epsilon:e}: {p} < p* = {p_star}"
            );
        }
    }
}

/// The largest measured degree at ε/2 per ε (10⁻³ … 10⁻⁸) at the levels' x of CH3.3's
/// scans (`tetraleaf-validate/results/helmholtz-ch3-3.md` §2 and §3) and CH4.3c2's
/// (`tetraleaf-validate/results/helmholtz-ch4-3c2.md`): (x, [p per ε]); the plateau scans'
/// envelope at their largest x, then the level scans. CH4.3c2's rows take the largest degree
/// over the workloads at one x and the smallest of their x (the cube at N = 10⁴ has a
/// slightly smaller box).
const MEASURED: [(f64, [usize; 6]); 16] = [
    (2.1651, [6, 9, 12, 15, 20, 24]),
    (1.6238, [6, 8, 11, 14, 18, 22]),
    (2.7063, [7, 8, 11, 14, 17, 20]),
    (3.2474, [7, 9, 11, 14, 17, 22]),
    (5.4127, [10, 11, 13, 15, 18, 21]),
    (6.4948, [10, 12, 14, 16, 19, 22]),
    (6.7862, [8, 10, 11, 13, 14, 16]),
    (10.8253, [15, 17, 19, 21, 23, 24]),
    (13.5725, [13, 16, 18, 20, 22, 24]),
    (21.6507, [26, 28, 31, 33, 35, 37]),
    (43.3018, [47, 51, 54, 57, 60, 62]),
    (64.9528, [69, 73, 77, 80, 83, 86]),
    (27.0637, [32, 34, 37, 39, 41, 44]),
    (54.1273, [58, 62, 65, 68, 71, 74]),
    (108.2478, [112, 117, 121, 126, 129, 132]),
    (216.4956, [218, 225, 230, 235, 240, 244]),
];

/// The largest measured degree at ε/2 per ε (10⁻³ … 10⁻⁸) with W1's constant density
/// (Helmholtz CH4.3c3, `tetraleaf-validate/results/helmholtz-ch4-3c3.md`: level scans at kD = 250,
/// 500 and 1000), at the smallest x of the scans of one level width.
const MEASURED_CONSTANT: [(f64, [usize; 6]); 6] = [
    (6.7659, [11, 13, 15, 16, 19, 22]),
    (13.5318, [18, 21, 23, 25, 26, 28]),
    (27.0636, [32, 35, 37, 39, 42, 44]),
    (54.1273, [60, 63, 67, 70, 72, 75]),
    (108.2547, [114, 119, 123, 127, 131, 134]),
    (216.5096, [225, 230, 236, 240, 245, 248]),
];

#[test]
fn the_calibrated_rule_covers_the_measured_degrees() {
    // The default, and CH4.3c3's rule without the margin (Helmholtz CH4.8b), which covered them.
    for rule in [DegreeRule::CALIBRATED, DegreeRule::CH4_3C3] {
        for (x, row) in MEASURED.into_iter().chain(MEASURED_CONSTANT) {
            for (epsilon, p) in EPSILONS.into_iter().zip(row) {
                let degree = rule.degree(x, epsilon);
                assert!(degree >= p, "x = {x}, ε = {epsilon:e}: {degree} < {p}");
            }
        }
    }
}

/// CH4.3c2's rule covered the random charges but missed four of the constant density's degrees
/// by one (Helmholtz CH4.3c3): x = 216.5 at 10⁻³ and 10⁻⁷, x = 13.5 at 10⁻⁸ (W1 at kD = 250 and
/// 500; the third tree, kD = 1000, needed 27).
#[test]
fn ch4_3c2s_rule_misses_the_constant_density() {
    let mut misses = Vec::new();
    for (x, row) in MEASURED.into_iter().chain(MEASURED_CONSTANT) {
        for (epsilon, p) in EPSILONS.into_iter().zip(row) {
            let rule = DegreeRule::CH4_3C2.degree(x, epsilon);
            if rule < p {
                misses.push((x, epsilon, p - rule));
            }
        }
    }
    assert_eq!(
        misses,
        [(13.5318, 1e-8, 1), (216.5096, 1e-3, 1), (216.5096, 1e-7, 1)]
    );
}

#[test]
fn the_calibrated_rule_is_at_most_s7s_and_monotone() {
    let xs: Vec<f64> = (-30..=33).map(|j| 2f64.powf(j as f64 / 4.0)).collect();
    let epsilons: Vec<f64> = (30..=100).map(|j| 10f64.powf(-j as f64 / 10.0)).collect();
    for &x in &xs {
        let k = Wavenumber::new(x, 0.0).unwrap();
        for (i, &epsilon) in epsilons.iter().enumerate() {
            let p = degree(&k, 1.0, epsilon);
            assert_eq!(p, DegreeRule::CALIBRATED.degree(x, epsilon));
            assert!(
                p <= s7_degree(&k, 1.0, epsilon),
                "x = {x}, ε = {epsilon:e}: {p} above S7's"
            );
            if i > 0 {
                assert!(p >= degree(&k, 1.0, epsilons[i - 1]), "not monotone in ε");
            }
            assert!(p >= degree(&k, 0.9, epsilon), "not monotone in x");
        }
    }
}

/// The refit's cap (Helmholtz CH4.3c3): CH4.3c3's rule, the default before CH4.8b's margin, at or
/// below its cap's rule,
/// max(⌈0.30 L² + 0.25 L + 2.60⌉, ⌈x + 0.82 (ln 1/ε)^{2/3} x^{1/3}⌉), everywhere on
/// 4 ≤ x ≤ 512 and 10⁻⁸ ≤ ε ≤ 10⁻³ by tenths of a decade; above CH3.3's rule by one at 39 of
/// those 5,763 points (x = 8–21 and ε ≤ 10^{−6.7}, where the constant density needs it), and
/// below it at x = 54–216 by 6–9 degrees at 10⁻³ and 1–3 at 10⁻⁸. CH4.3c2's rule at most CH3.3's
/// everywhere (its construction), equal to it at x ≤ 7.
#[test]
fn ch4_3c3s_rule_is_at_most_its_cap() {
    let cap = DegreeRule::gd(0.30, 0.25, 2.60, 0.82);
    let mut above_ch3_3 = 0;
    for k in 0..=112 {
        let x = 4.0 * 2f64.powf(f64::from(k) / 16.0);
        for j in 30..=80 {
            let epsilon = 10f64.powf(-f64::from(j) / 10.0);
            let (p, ch3_3) = (
                DegreeRule::CH4_3C3.degree(x, epsilon),
                DegreeRule::CH3_3.degree(x, epsilon),
            );
            assert!(
                p <= cap.degree(x, epsilon),
                "x = {x}, ε = {epsilon:e}: {p} above the cap's"
            );
            if p > ch3_3 {
                assert_eq!(p, ch3_3 + 1, "x = {x}, ε = {epsilon:e}");
                assert!(
                    (8.0..=21.0).contains(&x) && epsilon <= 2e-7,
                    "x = {x}, ε = {epsilon:e}"
                );
                above_ch3_3 += 1;
            }
            let before = DegreeRule::CH4_3C2.degree(x, epsilon);
            assert!(
                before <= ch3_3,
                "x = {x}, ε = {epsilon:e}: CH4.3c2's {before} above CH3.3's {ch3_3}"
            );
            if x <= 7.0 {
                assert_eq!(before, ch3_3, "x = {x}, ε = {epsilon:e}");
            }
        }
    }
    assert_eq!(above_ch3_3, 39);
    let below = |x: f64, epsilon: f64| {
        DegreeRule::CH3_3.degree(x, epsilon) - DegreeRule::CH4_3C3.degree(x, epsilon)
    };
    assert_eq!([54.1, 108.3, 216.5].map(|x| below(x, 1e-3)), [6, 8, 9]);
    assert_eq!([54.1, 108.3, 216.5].map(|x| below(x, 1e-8)), [1, 1, 3]);
}

/// The excess is taken at least 0 (the refit's e(ε) < 0 above ε ≈ 2 · 10⁻³), so at any ε the
/// high-frequency branch is at least ⌈x⌉; the cap is CH3.3's branch with coefficient 0.82; the
/// default's branch is CH4.3c3's plus one.
#[test]
fn the_high_branch_is_never_below_x() {
    let rule = DegreeRule::CH4_3C3;
    let cap = DegreeRule::gd(0.30, 0.25, 2.60, 0.82);
    assert!(rule.excess(1e-2) < 0.0 && rule.excess(1e-3) > 0.0);
    for x in [10.0, 100.0, 216.5, 1000.0] {
        for epsilon in [0.5, 0.1, 1e-2, 2e-3, 1e-3] {
            let high = rule.high(x, epsilon);
            assert!(high >= x.ceil() as usize, "x = {x}, ε = {epsilon:e}");
            assert!(high <= cap.high(x, epsilon), "x = {x}, ε = {epsilon:e}");
            assert_eq!(DegreeRule::CALIBRATED.high(x, epsilon), high + 1);
        }
    }
    // At ε = 10⁻² and x = 216.5: ⌈216.5 + 0 + 2⌉ = 219 (unclamped 216.5 − 0.22 · 6.0 + 2, 218).
    assert_eq!(rule.high(216.5, 1e-2), 219);
    let uncapped = DegreeRule { cap: None, ..rule };
    // The cap binds at small x: at x = 5 and 10⁻⁸, ⌈5 + 4.89 · 1.71 + 2⌉ = 16 against the cap's
    // ⌈5 + 0.82 · 6.98 · 1.71⌉ = 15; at x = 13.5 it does not, 28 both (CH3.3's 27).
    assert_eq!((uncapped.high(5.0, 1e-8), rule.high(5.0, 1e-8)), (16, 15));
    assert_eq!((uncapped.high(13.5, 1e-8), rule.high(13.5, 1e-8)), (28, 28));
    assert_eq!(DegreeRule::CH3_3.high(13.5, 1e-8), 27);
}

/// CH3.3's rule is kept as [`DegreeRule::CH3_3`]: the degrees of the default before CH4.3c2.
#[test]
fn ch3_3s_rule_is_kept() {
    let rule = DegreeRule::CH3_3;
    assert_eq!(rule, DegreeRule::gd(0.30, 0.25, 2.60, 0.80));
    // CH3.3's formula as it stood before CH4.3c2, restated: max(⌈0.30 L² + 0.25 L + 2.60⌉,
    // ⌈x + 0.80 (ln 1/ε)^{2/3} x^{1/3}⌉), the ceilings forgiving 10⁻⁹; the same degrees on the
    // tests' grid.
    let before = |x: f64, epsilon: f64| {
        let l = (1.0 / epsilon).log10();
        let up = |v: f64| (v - 1e-9).ceil().max(0.0) as usize;
        up((0.30 * l + 0.25) * l + 2.60).max(up(x + 0.80
            * (1.0 / epsilon).ln().powf(2.0 / 3.0)
            * x.cbrt()))
    };
    for j in -30..=36 {
        let x = 2f64.powf(f64::from(j) / 4.0);
        for i in 30..=100 {
            let epsilon = 10f64.powf(-f64::from(i) / 10.0);
            assert_eq!(
                rule.degree(x, epsilon),
                before(x, epsilon),
                "x = {x}, ε = {epsilon:e}"
            );
        }
    }
    // kD = 100 on the unit cube at 10⁻⁶ (the module example): 35 and 22, CH4.3c2's too (its
    // cap binds there); CH4.3c3's 34 and 21, the default's 35 and 22.
    let x = 100.0 * 3f64.sqrt() / 8.0;
    assert_eq!(rule.degree(x, 1e-6), 35);
    assert_eq!(rule.degree(x / 2.0, 1e-6), 22);
    assert_eq!(DegreeRule::CH4_3C2.degree(x, 1e-6), 35);
    assert_eq!(DegreeRule::CH4_3C2.degree(x / 2.0, 1e-6), 22);
    assert_eq!(DegreeRule::CH4_3C3.degree(x, 1e-6), 34);
    assert_eq!(DegreeRule::CH4_3C3.degree(x / 2.0, 1e-6), 21);
    assert_eq!(DegreeRule::CALIBRATED.degree(x, 1e-6), 35);
    assert_eq!(DegreeRule::CALIBRATED.degree(x / 2.0, 1e-6), 22);
    // x = 216.5 at 10⁻³ and 10⁻⁸: CH3.3's 234 and 251, CH4.3c2's 224 and 248, CH4.3c3's 225 and
    // 248, the default's 226 and 249.
    let at = |r: &DegreeRule| [1e-3, 1e-8].map(|e| r.degree(216.5, e));
    assert_eq!(at(&rule), [234, 251]);
    assert_eq!(at(&DegreeRule::CH4_3C2), [224, 248]);
    assert_eq!(at(&DegreeRule::CH4_3C3), [225, 248]);
    assert_eq!(at(&DegreeRule::CALIBRATED), [226, 249]);
}

/// CH4.3c3's rule is kept as [`DegreeRule::CH4_3C3`] (Helmholtz CH4.8b): the default before, its
/// constants those of CH4.3c3's report; the default is it with one degree added to the
/// high-frequency branch after the cap, the plateau unchanged (CH4.8a's question 2, signed off on
/// #260), so at every x and ε it is max(plateau, CH4.3c3's branch + 1).
#[test]
fn the_default_is_ch4_3c3s_rule_with_one_degree_after_the_cap() {
    let rule = DegreeRule::CH4_3C3;
    assert_eq!(
        rule,
        DegreeRule {
            c: 2.00,
            a: -0.55,
            b: -4.66,
            d: 2.0,
            cap: Some(0.82),
            ..DegreeRule::CH3_3
        }
    );
    assert_eq!(rule.margin, 0);
    assert_eq!(DegreeRule::CH4_8B, DegreeRule { margin: 1, ..rule });
    for k in 0..=160 {
        let x = 2f64.powf(f64::from(k) / 16.0 - 1.0);
        for j in 30..=80 {
            let epsilon = 10f64.powf(-f64::from(j) / 10.0);
            let p = DegreeRule::CALIBRATED.degree(x, epsilon);
            assert_eq!(
                DegreeRule::CALIBRATED.plateau(epsilon),
                rule.plateau(epsilon)
            );
            assert_eq!(
                p,
                rule.plateau(epsilon).max(rule.high(x, epsilon) + 1),
                "x = {x}, ε = {epsilon:e}"
            );
            let before = rule.degree(x, epsilon);
            assert!(p == before || p == before + 1, "x = {x}, ε = {epsilon:e}");
        }
    }
}

/// The degrees CH4.8a ran (`tetraleaf-validate/results/helmholtz-ch4-8a.md` §5 and §9, W1 and W2
/// on the unit cube at kD = 250 and 500): `h1` the default's, and the default before CH4.8b
/// CH4.3c3's rule's, on every level from 2 whose degree the waves did not raise to their resolving
/// degree p_w (28 at 10⁻⁷, 32 at 10⁻⁸, levels of x ≤ 13.5 there).
#[test]
fn the_degrees_ch4_8a_ran() {
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    // W2 at kD = 500, levels 2–8 (x = 108.25, 54.13, …, 1.69); `None` where p_w ran.
    let h1: [(f64, [Option<usize>; 7]); 6] = [
        (1e-3, [116, 61, 33, 19, 12, 8, 7].map(Some)),
        (1e-4, [121, 65, 36, 22, 14, 10, 9].map(Some)),
        (1e-5, [125, 68, 39, 24, 16, 12, 12].map(Some)),
        (1e-6, [129, 71, 41, 26, 17, 15, 15].map(Some)),
        (
            1e-7,
            [Some(132), Some(74), Some(43), None, None, None, None],
        ),
        (
            1e-8,
            [Some(135), Some(76), Some(45), None, None, None, None],
        ),
    ];
    let before: [(f64, [Option<usize>; 7]); 6] = [
        (1e-3, [115, 60, 32, 18, 11, 7, 7].map(Some)),
        (1e-4, [120, 64, 35, 21, 13, 9, 9].map(Some)),
        (1e-5, [124, 67, 38, 23, 15, 12, 12].map(Some)),
        (1e-6, [128, 70, 40, 25, 16, 15, 15].map(Some)),
        (
            1e-7,
            [Some(131), Some(73), Some(42), None, None, None, None],
        ),
        (
            1e-8,
            [Some(134), Some(75), Some(44), None, None, None, None],
        ),
    ];
    for (kd, first) in [(500.0, 0), (250.0, 1)] {
        let k = Wavenumber::new(kd, 0.0).unwrap();
        for (table, rule) in [
            (&h1, DegreeRule::CALIBRATED),
            (&before, DegreeRule::CH4_3C3),
        ] {
            for (epsilon, row) in table {
                let degrees = Degrees::Tolerance(*epsilon)
                    .resolve_with(&rule, &k, &domain, 9 - first)
                    .unwrap();
                for (l, ran) in (2..9 - first).zip(&row[first..]) {
                    if let Some(p) = ran {
                        assert_eq!(degrees[l], *p, "kD = {kd}, ε = {epsilon:e}, level {l}");
                    }
                }
            }
        }
        assert_eq!(
            Degrees::Tolerance(1e-6)
                .resolve(&k, &domain, 9 - first)
                .unwrap(),
            Degrees::Tolerance(1e-6)
                .resolve_with(&DegreeRule::CALIBRATED, &k, &domain, 9 - first)
                .unwrap()
        );
    }
}

/// `h1` as CH4.8a ran it (the default's constants with d = 3 and no cap, no margin) against the
/// default (the margin after the cap): the same degree on 4 ≤ x ≤ 512 and 10⁻⁸ ≤ ε ≤ 10⁻³ but at
/// four isolated points where CH4.3c3's cap binds, within x = 7.1–13.5 and ε ≤ 2 · 10⁻⁷ (CH4.8a's
/// report §1), where `h1` is one degree more, at most the waves' resolving degree p_w (28 for
/// 10⁻⁷ ≤ ε < 10⁻⁶, 32 below), which a level with a quadrature runs above both.
#[test]
fn h1_as_run_against_the_default() {
    let h1 = DegreeRule {
        d: 3.0,
        cap: None,
        ..DegreeRule::CH4_3C3
    };
    let mut more = 0;
    for k in 0..=112 {
        let x = 4.0 * 2f64.powf(f64::from(k) / 16.0);
        for j in 30..=80 {
            let epsilon = 10f64.powf(-f64::from(j) / 10.0);
            let (ran, p) = (
                h1.degree(x, epsilon),
                DegreeRule::CALIBRATED.degree(x, epsilon),
            );
            if ran != p {
                assert_eq!(ran, p + 1, "x = {x}, ε = {epsilon:e}");
                assert!(
                    (7.1..=13.5).contains(&x) && epsilon <= 2e-7,
                    "x = {x}, ε = {epsilon:e}"
                );
                let p_w = if epsilon < 1e-7 { 32 } else { 28 };
                assert!(
                    ran <= p_w,
                    "x = {x}, ε = {epsilon:e}: {ran} above p_w = {p_w}"
                );
                more += 1;
            }
        }
    }
    assert_eq!(more, 4);
}

/// CH4.3c2's rule is kept as [`DegreeRule::CH4_3C2`] (Helmholtz CH4.3c3): the default before.
#[test]
fn ch4_3c2s_rule_is_kept() {
    let rule = DegreeRule::CH4_3C2;
    assert_eq!(
        rule,
        DegreeRule {
            c: 2.30,
            a: -0.75,
            b: -5.73,
            d: 5.0,
            cap: Some(0.80),
            ..DegreeRule::CH3_3
        }
    );
    // Its degrees at CH4.3c2's measured x (its report §2, "the rule").
    let at = |x: f64| [1e-3, 1e-8].map(|e| rule.degree(x, e));
    assert_eq!(at(27.0637), [34, 44]);
    assert_eq!(at(54.1273), [61, 76]);
    assert_eq!(at(108.2478), [115, 134]);
    assert_eq!(at(216.4956), [224, 248]);
}

#[test]
fn degree_rule_shapes() {
    // S7's closed form is γ = 0, α = 6, β = −2, C = 1 (up to the forgiving ceilings).
    let s7 = DegreeRule::gd(0.0, 6.0, -2.0, 1.0);
    for (ka, row) in ROWS {
        for (epsilon, (_, closed)) in EPSILONS.into_iter().zip(row) {
            assert_eq!(
                s7.degree(ka, epsilon),
                closed,
                "k a = {ka}, ε = {epsilon:e}"
            );
        }
    }
    // The ceilings forgive 10⁻⁹: 2.5 · 6 + 1 = 16 exactly at ε = 10⁻⁶.
    let rule = DegreeRule::gd(0.0, 2.5, 1.0, 0.0);
    assert_eq!(rule.plateau(1e-6), 16);
    assert_eq!(rule.high(0.0, 1e-6), 0);
    assert_eq!(rule.degree(20.0, 1e-6), 20);
}

#[test]
fn complex_k_takes_its_real_part() {
    let real = Wavenumber::new(30.0, 0.0).unwrap();
    let complex = Wavenumber::new(30.0, 3.0).unwrap();
    for epsilon in EPSILONS {
        assert_eq!(degree(&complex, 0.7, epsilon), degree(&real, 0.7, epsilon));
    }
}

#[test]
fn resolve() {
    let domain = Domain::new(&PhysicalBox::new([-1.0, -1.0, -1.0, 3.0, 3.0, 3.0])).unwrap();
    let k = Wavenumber::new(50.0, 0.0).unwrap();
    // Side 4: r₂ = 0.5, x₂ = 50 · 0.866 = 43.3. CH4.3c3's branch, e(10⁻⁸) = 2.00 · 18.42^{2/3}
    // − 4.4 − 4.66 = 4.89, gives 43.3 + 4.89 · 43.3^{1/3} + 2 = 62.48, below the cap
    // 43.3 + 0.82 · 6.975 · 3.512 = 63.39: 63, the default's 64; level 3 38 and 39; level 4
    // (x = 10.8) the cap 10.83 + 0.82 · 6.975 · 2.213 = 23.49: 24 and the default's 25 above the
    // plateau ⌈0.30 · 64 + 0.25 · 8 + 2.60⌉ = 24; level 5 the plateau.
    let degrees = Degrees::Tolerance(1e-8).resolve(&k, &domain, 6).unwrap();
    assert_eq!(degrees, [0, 0, 64, 39, 25, 24]);
    // CH3.3's rule, named: CH4.3c3's degrees here; at 10⁻³ the refit is lower on level 2.
    let ch3_3 = Degrees::Tolerance(1e-8)
        .resolve_with(&DegreeRule::CH3_3, &k, &domain, 6)
        .unwrap();
    assert_eq!(ch3_3, [0, 0, 63, 38, 24, 24]);
    assert_eq!(
        Degrees::Tolerance(1e-8)
            .resolve_with(&DegreeRule::CH4_3C3, &k, &domain, 6)
            .unwrap(),
        ch3_3
    );
    assert_eq!(
        Degrees::Tolerance(1e-8)
            .resolve_with(&DegreeRule::CALIBRATED, &k, &domain, 6)
            .unwrap(),
        degrees
    );
    let at_1e3 = |rule: &DegreeRule| {
        Degrees::Tolerance(1e-3)
            .resolve_with(rule, &k, &domain, 6)
            .unwrap()
    };
    assert_eq!(at_1e3(&DegreeRule::CALIBRATED), [0, 0, 50, 28, 16, 11]);
    assert_eq!(at_1e3(&DegreeRule::CH4_3C3), [0, 0, 49, 27, 15, 10]);
    assert_eq!(at_1e3(&DegreeRule::CH4_3C2), [0, 0, 50, 28, 17, 11]);
    assert_eq!(at_1e3(&DegreeRule::CH3_3), [0, 0, 54, 30, 18, 11]);
    // S7's closed form: 68 on level 2, its floor ⌈6 · 8⌉ − 2 = 46 below.
    let s7: Vec<usize> = (2..6)
        .map(|l| s7_degree(&k, 3f64.sqrt() * radius(l, &domain), 1e-8))
        .collect();
    assert_eq!(s7, [68, 46, 46, 46]);

    let named = Degrees::PerLevel(vec![1, 2, 3, 4, 5]);
    assert_eq!(named.resolve(&k, &domain, 3).unwrap(), [1, 2, 3]);
    assert_eq!(
        named.resolve(&k, &domain, 6),
        Err(DegreeError::TooFewLevels {
            given: 5,
            levels: 6
        })
    );
    for epsilon in [0.0, 1.0, -1e-6, f64::NAN] {
        assert!(matches!(
            Degrees::Tolerance(epsilon).resolve(&k, &domain, 3),
            Err(DegreeError::Tolerance(_))
        ));
    }
}

/// The rules without a Yukawa term (every rule before CH2.3d1's; `CH4_8B` the default before
/// CH2.3d2) give Yukawa the plateau, as before, and real and complex k their degree at Re(k) a;
/// CH2.3d2's and CH2.3d1's rules give real and complex k the default's degrees before CH2.3d2
/// (Helmholtz CH2.3d1, CH2.3d2), and the default gives them to real k (complex k reads its own
/// term since CH5.1b, [`complex_degrees_by_rule`]).
#[test]
fn rules_without_a_yukawa_term_are_unchanged() {
    let kinds = [
        Wavenumber::new(0.0, 40.0).unwrap(),
        Wavenumber::new(40.0, 0.0).unwrap(),
        Wavenumber::new(40.0, 4.0).unwrap(),
    ];
    for rule in [
        DegreeRule::CH4_8B,
        DegreeRule::CH4_3C3,
        DegreeRule::CH4_3C2,
        DegreeRule::CH3_3,
    ] {
        assert_eq!(rule.yukawa, None);
        for k in &kinds {
            for a in [1e-3, 0.05, 0.2, 0.8] {
                for epsilon in EPSILONS {
                    assert_eq!(
                        rule.degree_for(k, a, 8.0 * a, epsilon),
                        rule.degree(k.re() * a, epsilon)
                    );
                }
            }
        }
    }
    for k in &kinds[1..] {
        for a in [1e-3, 0.05, 0.2, 0.8] {
            for epsilon in EPSILONS {
                let before = DegreeRule::CH4_8B.degree(k.re() * a, epsilon);
                for rule in [DegreeRule::CH2_3D2, DegreeRule::CH2_3D1] {
                    assert_eq!(rule.degree_for(k, a, 8.0 * a, epsilon), before);
                    assert_eq!(rule.degree(k.re() * a, epsilon), before);
                }
                if k.im() == 0.0 {
                    assert_eq!(
                        DegreeRule::CALIBRATED.degree_for(k, a, 8.0 * a, epsilon),
                        before
                    );
                }
                assert_eq!(DegreeRule::CALIBRATED.degree(k.re() * a, epsilon), before);
                assert_eq!(degree(k, a, epsilon), before);
            }
        }
    }
}

/// The default carries CH2.3d2's Yukawa term (CH2.3d1's with c₂ lowered from 0.15 to 0.10), as
/// `CH2_3D2` does, the default without CH5.1b's complex-k term; `CH2_3D1` is `CH2_3D2` with
/// CH2.3d1's term, and `CH4_8B`, the default before CH2.3d2, `CH2_3D2` without a term, Yukawa on
/// the plateau (Helmholtz CH2.3d2). The default's Yukawa degrees are never below `CH2_3D1`'s, so
/// every point CH2.3d1's term covered stays covered.
#[test]
fn the_default_carries_the_yukawa_term() {
    assert_eq!(DegreeRule::CALIBRATED.yukawa, Some(CH2_3D2_YUKAWA));
    assert_eq!(
        CH2_3D2_YUKAWA,
        YukawaTerm {
            damping: 0.10,
            ..CH2_3D1_YUKAWA
        }
    );
    assert_eq!(DegreeRule::CH2_3D2.yukawa, Some(CH2_3D2_YUKAWA));
    assert_eq!(
        DegreeRule::CH2_3D1,
        DegreeRule {
            yukawa: Some(CH2_3D1_YUKAWA),
            ..DegreeRule::CH2_3D2
        }
    );
    assert_eq!(
        DegreeRule::CH4_8B,
        DegreeRule {
            yukawa: None,
            ..DegreeRule::CH2_3D2
        }
    );
    let k = Wavenumber::new(0.0, 1.0).unwrap();
    for kappa_a0 in [0.5, 2.0, 30.0, 300.0, 3000.0] {
        for kappa_a in [0.0, 0.1, 1.0, 8.0, 30.0] {
            for epsilon in EPSILONS {
                assert_eq!(
                    DegreeRule::CH4_8B.degree_for(&k, kappa_a, kappa_a0, epsilon),
                    DegreeRule::CH4_8B.plateau(epsilon)
                );
                let term = CH2_3D2_YUKAWA.tolerance(kappa_a, kappa_a0, epsilon);
                let p = DegreeRule::CALIBRATED.degree_for(&k, kappa_a, kappa_a0, epsilon);
                assert_eq!(p, DegreeRule::CALIBRATED.plateau(term));
                assert!(p >= DegreeRule::CH2_3D1.degree_for(&k, kappa_a, kappa_a0, epsilon));
            }
        }
    }
}

/// A Yukawa term read by hand: ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)) and the plateau at
/// it, at CH2.3d1's constants.
#[test]
fn a_yukawa_term_by_hand() {
    let term = YukawaTerm {
        scale: 0.5,
        damping: 0.15,
    };
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-15 * b;
    // c κ a₀ ≤ 1: ε itself, whatever κ a.
    assert_eq!(term.tolerance(1.0, 2.0, 1e-6), 1e-6);
    assert_eq!(term.tolerance(0.0, 0.5, 1e-6), 1e-6);
    // κ a₀ = 20: ε / 10 at κ a = 0, ε e^{0.15} / 10 at 1, ε again from ln 10 / 0.15 ≈ 15.35.
    assert!(close(term.tolerance(0.0, 20.0, 1e-6), 1e-7));
    assert!(close(term.tolerance(1.0, 20.0, 1e-6), 1e-7 * 0.15f64.exp()));
    assert_eq!(term.tolerance(16.0, 20.0, 1e-8), 1e-8);
    let rule = DegreeRule {
        yukawa: Some(term),
        ..DegreeRule::CALIBRATED
    };
    // κ = 20, a = 0.05, a₀ = 1: κ a = 1, κ a₀ = 20; the plateau at 1.16·10⁻⁷, 19 (15 at 10⁻⁶).
    let yukawa = Wavenumber::new(0.0, 20.0).unwrap();
    assert_eq!(rule.degree_for(&yukawa, 0.05, 1.0, 1e-6), 19);
    assert_eq!(rule.degree_for(&yukawa, 0.0, 1.0, 1e-6), 20);
    // κ a = 10: the plateau at 4.5·10⁻⁹, 26 (24 at 10⁻⁸); κ a = 16, the plateau, 24.
    assert_eq!(rule.degree_for(&yukawa, 0.5, 1.0, 1e-8), 26);
    assert_eq!(rule.degree_for(&yukawa, 0.8, 1.0, 1e-8), 24);
    // κ a₀ = 2 (c κ a₀ = 1): the plateau.
    assert_eq!(rule.degree_for(&yukawa, 0.05, 0.1, 1e-6), 15);
}

/// CH2.3d1's rule on Yukawa: never below the plateau, the plateau where c κ a₀ ≤ 1, never falling
/// as ε falls nor rising as κ a rises (κ a₀ fixed), and rising with κ a₀ (κ a fixed).
#[test]
fn ch2_3d1_on_yukawa() {
    let rule = DegreeRule::CH2_3D1;
    let term = CH2_3D1_YUKAWA;
    assert_eq!(rule.yukawa, Some(term));
    let k = Wavenumber::new(0.0, 1.0).unwrap();
    for j in 0..=40 {
        let kappa_a0 = 1e-2 * 10f64.powf(j as f64 / 8.0);
        let mut by_kappa_a = vec![usize::MAX; 61];
        for i in 0..=200 {
            let kappa_a = kappa_a0 * 10f64.powf(-(i as f64) / 40.0);
            let mut previous = 0;
            for (d, last) in by_kappa_a.iter_mut().enumerate() {
                let epsilon = 1e-3 * 10f64.powf(-(d as f64) / 10.0);
                let p = rule.degree_for(&k, kappa_a, kappa_a0, epsilon);
                let at = format!("κ a = {kappa_a}, κ a₀ = {kappa_a0}, ε = {epsilon:e}");
                assert!(p >= rule.plateau(epsilon), "{at}");
                if term.scale * kappa_a0 <= 1.0 {
                    assert_eq!(p, rule.plateau(epsilon), "{at}");
                }
                assert!(p >= previous, "{at}: {p} < {previous}");
                // κ a falls along i: the degree never falls with it.
                assert!(*last == usize::MAX || p >= *last, "{at}: {p} < {last}");
                previous = p;
                *last = p;
            }
        }
    }
    for kappa_a in [0.0f64, 0.5, 4.0, 16.0] {
        for epsilon in EPSILONS {
            let mut previous = 0;
            for j in 0..=40 {
                let kappa_a0 = kappa_a.max(1e-2) * 10f64.powf(j as f64 / 8.0);
                let p = rule.degree_for(&k, kappa_a, kappa_a0, epsilon);
                assert!(
                    p >= previous,
                    "κ a = {kappa_a}, κ a₀ = {kappa_a0}, ε = {epsilon:e}"
                );
                previous = p;
            }
        }
    }
}

/// `Degrees::resolve_with` under CH2.3d1's rule on Yukawa reads a₀ as the domain's circumradius,
/// √3 r_0: by hand on the unit cube at κ = 40 (κ a₀ = 34.64; level 2: κ a = 8.66, ε_l = 10⁻⁶ ·
/// e^{1.299} / 17.32 = 2.1 · 10⁻⁷, the plateau there 18), the same degrees on a cube of side 4 at
/// κ = 10 (the same κ a and κ a₀), and the plateau at κ = 1 (c κ a₀ ≤ 1).
#[test]
fn ch2_3d1_reads_the_domains_circumradius() {
    let rule = DegreeRule::CH2_3D1;
    let resolve = |kappa: f64, side: f64| {
        let k = Wavenumber::new(0.0, kappa).unwrap();
        let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, side, side, side])).unwrap();
        Degrees::Tolerance(1e-6)
            .resolve_with(&rule, &k, &domain, 7)
            .unwrap()
    };
    assert_eq!(resolve(40.0, 1.0), [0, 0, 18, 19, 20, 20, 20]);
    assert_eq!(resolve(10.0, 4.0), [0, 0, 18, 19, 20, 20, 20]);
    assert_eq!(resolve(1.0, 1.0), [0, 0, 15, 15, 15, 15, 15]);
    // The default carries the term with c₂ = 0.10 since CH2.3d2 (level 2: ε_l = 10⁻⁶ · e^{0.866}
    // / 17.32 = 1.4 · 10⁻⁷, 19; level 6: 6.1 · 10⁻⁸, 21); the default before left Yukawa on the
    // plateau.
    let k = Wavenumber::new(0.0, 40.0).unwrap();
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    assert_eq!(
        Degrees::Tolerance(1e-6).resolve(&k, &domain, 7).unwrap(),
        [0, 0, 19, 20, 20, 20, 21]
    );
    assert_eq!(
        Degrees::Tolerance(1e-6)
            .resolve_with(&DegreeRule::CH4_8B, &k, &domain, 7)
            .unwrap(),
        [0, 0, 15, 15, 15, 15, 15]
    );
}

/// CH2.3d1's level scans on Yukawa (tetraleaf-validate/results/helmholtz-ch2-3d1.md): every
/// degree above the plateau, (κ a, κ a₀, ε, the largest p at ε/2 over the trees and densities),
/// where c κ a₀ > 1. Two points above the plateau lie below (κ a₀ = 0.009 and 0.866, 16 at 10⁻⁶,
/// random charges): the plateau's own, which the term leaves alone.
const MEASURED_YUKAWA: [(f64, f64, f64, usize); 63] = [
    (0.0406, 2.598, 1e-06, 16),
    (0.1353, 8.66, 1e-06, 17),
    (0.1353, 8.66, 1e-05, 14),
    (0.1353, 8.66, 1e-04, 10),
    (0.406, 25.981, 1e-08, 26),
    (0.406, 25.981, 1e-07, 22),
    (0.406, 25.981, 1e-06, 18),
    (0.406, 25.981, 1e-05, 15),
    (0.406, 25.981, 1e-04, 12),
    (0.406, 25.981, 1e-03, 9),
    (0.6766, 43.302, 1e-08, 26),
    (0.6766, 43.302, 1e-07, 23),
    (0.6766, 43.302, 1e-06, 20),
    (0.6766, 43.302, 1e-05, 16),
    (0.6766, 43.302, 1e-04, 12),
    (0.6766, 43.302, 1e-03, 9),
    (0.8119, 25.981, 1e-06, 16),
    (0.8119, 25.981, 1e-05, 13),
    (0.8119, 25.981, 1e-04, 11),
    (0.8119, 25.981, 1e-03, 8),
    (1.3532, 43.302, 1e-06, 17),
    (1.3532, 43.302, 1e-05, 14),
    (1.3532, 43.302, 1e-04, 11),
    (1.3532, 43.302, 1e-03, 8),
    (1.3532, 86.603, 1e-08, 28),
    (1.3532, 86.603, 1e-07, 24),
    (1.3532, 86.603, 1e-06, 20),
    (1.3532, 86.603, 1e-05, 17),
    (1.3532, 86.603, 1e-04, 14),
    (1.3532, 86.603, 1e-03, 10),
    (1.6238, 25.981, 1e-06, 16),
    (1.6238, 25.981, 1e-05, 13),
    (1.6238, 25.981, 1e-04, 11),
    (1.6238, 25.981, 1e-03, 8),
    (2.7063, 43.302, 1e-06, 17),
    (2.7063, 43.302, 1e-05, 14),
    (2.7063, 43.302, 1e-04, 11),
    (2.7063, 43.302, 1e-03, 8),
    (2.7063, 86.603, 1e-08, 25),
    (2.7063, 86.603, 1e-07, 21),
    (2.7063, 86.603, 1e-06, 18),
    (2.7063, 86.603, 1e-05, 15),
    (2.7063, 86.603, 1e-04, 11),
    (2.7063, 86.603, 1e-03, 9),
    (3.2476, 25.981, 1e-04, 10),
    (4.0595, 259.81, 1e-08, 29),
    (4.0595, 259.81, 1e-07, 26),
    (4.0595, 259.81, 1e-06, 23),
    (4.0595, 259.81, 1e-05, 18),
    (4.0595, 259.81, 1e-04, 15),
    (4.0595, 259.81, 1e-03, 11),
    (5.4127, 86.603, 1e-06, 17),
    (5.4127, 86.603, 1e-05, 13),
    (5.4127, 86.603, 1e-04, 10),
    (8.119, 259.81, 1e-08, 27),
    (8.119, 259.81, 1e-07, 22),
    (8.119, 259.81, 1e-06, 18),
    (8.119, 259.81, 1e-05, 14),
    (13.5317, 866.032, 1e-08, 31),
    (13.5317, 866.032, 1e-07, 26),
    (13.5317, 866.032, 1e-06, 22),
    (13.5317, 866.032, 1e-05, 17),
    (13.5317, 866.032, 1e-04, 11),
];

/// CH2.3d2's level scans on the refined tree (W2 at n = 3 · 10⁴ with its cap at 100 times the
/// density and 16-point leaves, ten levels; κD 3–300, both densities, six ε;
/// tetraleaf-validate/results/helmholtz-ch2-3d2.md §5, `ch2-3d2-tables.py measured`): every degree
/// above the plateau where c κ a₀ > 1, as [`MEASURED_YUKAWA`].
const MEASURED_YUKAWA_REFINED: [(f64, f64, f64, usize); 28] = [
    (0.3383, 86.602, 1e-08, 26),
    (0.3383, 86.602, 1e-07, 21),
    (0.3383, 86.602, 1e-06, 17),
    (0.3383, 86.602, 1e-05, 13),
    (0.3383, 86.602, 1e-04, 10),
    (0.5074, 259.807, 1e-06, 17),
    (0.5074, 259.807, 1e-05, 13),
    (0.5074, 259.807, 1e-04, 10),
    (0.6766, 86.602, 1e-06, 16),
    (0.6766, 86.602, 1e-05, 13),
    (0.6766, 86.602, 1e-04, 10),
    (1.0149, 259.807, 1e-08, 28),
    (1.0149, 259.807, 1e-07, 23),
    (1.0149, 259.807, 1e-06, 18),
    (1.0149, 259.807, 1e-05, 14),
    (1.0149, 259.807, 1e-04, 11),
    (1.0149, 259.807, 1e-03, 8),
    (1.3532, 86.602, 1e-06, 16),
    (1.3532, 86.602, 1e-04, 10),
    (2.0297, 259.807, 1e-08, 25),
    (2.0297, 259.807, 1e-07, 21),
    (2.0297, 259.807, 1e-06, 17),
    (2.0297, 259.807, 1e-05, 13),
    (2.0297, 259.807, 1e-04, 10),
    (2.0297, 259.807, 1e-03, 8),
    (4.0595, 259.807, 1e-08, 26),
    (4.0595, 259.807, 1e-07, 21),
    (4.0595, 259.807, 1e-06, 16),
];

/// CH2.3d1's rule (as signed off) and the default (its term with c₂ lowered, CH2.3d2) each cover
/// every degree of [`MEASURED_YUKAWA`] and [`MEASURED_YUKAWA_REFINED`].
#[test]
fn ch2_3d1_covers_the_measured_yukawa_degrees() {
    let k = Wavenumber::new(0.0, 1.0).unwrap();
    for rule in [DegreeRule::CH2_3D1, DegreeRule::CALIBRATED] {
        for (kappa_a, kappa_a0, epsilon, measured) in
            MEASURED_YUKAWA.into_iter().chain(MEASURED_YUKAWA_REFINED)
        {
            assert!(measured > rule.plateau(epsilon));
            let p = rule.degree_for(&k, kappa_a, kappa_a0, epsilon);
            assert!(
                p >= measured,
                "{rule:?}: κ a = {kappa_a}, κ a₀ = {kappa_a0}, ε = {epsilon:e}: {p} < {measured}"
            );
        }
    }
}

/// Complex k's degrees by [`ComplexDegrees`] (Helmholtz CH5.1b): every rule before it reads Re(k) a
/// (`RealPart`), CH5.1b's is CH2.3d2's rule with `Scaled(CH5_1B_COMPLEX)` and the default (since
/// Helmholtz CH5.4b2) with `Scaled(CH5_4B_COMPLEX)`; `Larger` is the larger of that and Yukawa's degree at κ = Im k,
/// `Tightened` the rule at Yukawa's tolerance; on real k and on Yukawa all three are the same; with
/// no Yukawa term all three are `RealPart`; `Tightened` ≥ `Larger` ≥ `RealPart`, and none falls as
/// ε falls.
#[test]
fn complex_degrees_by_rule() {
    for rule in [
        DegreeRule::CH3_3,
        DegreeRule::CH4_3C2,
        DegreeRule::CH4_3C3,
        DegreeRule::CH4_8B,
        DegreeRule::CH2_3D1,
        DegreeRule::CH2_3D2,
    ] {
        assert_eq!(rule.complex, ComplexDegrees::RealPart);
    }
    // The enum's default is the builder's term (review 2026-12-06, P10; RealPart until group I).
    assert_eq!(ComplexDegrees::default(), DegreeRule::CALIBRATED.complex);
    assert_eq!(
        DegreeRule::CH5_1B,
        DegreeRule {
            complex: ComplexDegrees::Scaled(CH5_1B_COMPLEX),
            ..DegreeRule::CH2_3D2
        }
    );
    // The default from Helmholtz CH5.4b2 to CH2.3h: CH5.1b's ramp with the model's field-norm part.
    assert_eq!(
        DegreeRule::CH5_4B,
        DegreeRule {
            complex: ComplexDegrees::Scaled(CH5_4B_COMPLEX),
            ..DegreeRule::CH2_3D2
        }
    );
    // The default from CH2.3h (group D's D-1 and D-2) to CH2.3i: the field-norm part alone, the plateau
    // without gradients.
    assert_eq!(
        DegreeRule::CH2_3H,
        DegreeRule {
            complex: ComplexDegrees::Scaled(CH2_3H_COMPLEX),
            potentials: PotentialDegrees::Plateau,
            ..DegreeRule::CH2_3D2
        }
    );
    // CH2.3i's: CH2.3h's with the term's factor on sparse trees.
    assert_eq!(
        DegreeRule::CH2_3I,
        DegreeRule {
            sparse: Some(CH2_3I_SPARSE),
            ..DegreeRule::CH2_3H
        }
    );
    // The default since CH2.3k: CH2.3i's with the factor on surface trees alone.
    assert_eq!(
        DegreeRule::CALIBRATED,
        DegreeRule {
            sparse: Some(CH2_3K_SPARSE),
            ..DegreeRule::CH2_3I
        }
    );
    assert_eq!(
        CH5_4B_COMPLEX,
        ComplexTerm {
            norm: Some(FieldNorm::MODEL),
            ..CH5_1B_COMPLEX
        }
    );
    assert!((FieldNorm::MODEL.rate - 2.0 / 3f64.sqrt()).abs() <= 1e-15);
    assert!((FieldNorm::MODEL.size - 1.0 / 3f64.sqrt()).abs() <= 1e-15);
    assert_eq!(
        CH5_1B_COMPLEX,
        ComplexTerm {
            scale: 12.0,
            damping: 0.10,
            cap: 100.0,
            norm: None,
        }
    );
    assert_eq!(DegreeRule::CH5_1B.complex.term(), Some(CH5_1B_COMPLEX));
    assert_eq!(DegreeRule::CH5_4B.complex.term(), Some(CH5_4B_COMPLEX));
    assert_eq!(DegreeRule::CALIBRATED.complex.term(), Some(CH2_3H_COMPLEX));
    let with = |complex| DegreeRule {
        complex,
        ..DegreeRule::CH2_3D2
    };
    let (real_part, larger, tightened) = (
        DegreeRule::CH2_3D2,
        with(ComplexDegrees::Larger),
        with(ComplexDegrees::Tightened),
    );
    let term = CH2_3D2_YUKAWA;
    for (re, im) in [(1.0, 0.0), (0.0, 1.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        for a0 in [0.5, 30.0, 500.0] {
            for a in [0.0, 0.3, 4.0, 60.0] {
                for epsilon in EPSILONS {
                    let p = real_part.degree_for(&k, a, a0, epsilon);
                    assert_eq!(larger.degree_for(&k, a, a0, epsilon), p);
                    assert_eq!(tightened.degree_for(&k, a, a0, epsilon), p);
                }
            }
        }
    }
    for (re, im) in [(1.0, 0.02), (1.0, 0.1), (1.0, 0.6), (1.0, 3.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        for a0 in [0.5, 30.0, 500.0] {
            for a in [0.01, 0.3, 4.0, 60.0] {
                let mut previous = [0; 3];
                for d in 0..=50 {
                    let epsilon = 1e-3 * 10f64.powf(-(d as f64) / 10.0);
                    let at = format!("k = {re} + {im}i, a = {a}, a₀ = {a0}, ε = {epsilon:e}");
                    let tolerance = term.tolerance(im * a, im * a0, epsilon);
                    let p = [
                        real_part.degree_for(&k, a, a0, epsilon),
                        larger.degree_for(&k, a, a0, epsilon),
                        tightened.degree_for(&k, a, a0, epsilon),
                    ];
                    assert_eq!(p[0], real_part.degree(re * a, epsilon), "{at}");
                    assert_eq!(p[1], p[0].max(real_part.plateau(tolerance)), "{at}");
                    assert_eq!(p[2], real_part.degree(re * a, tolerance), "{at}");
                    assert!(p[2] >= p[1] && p[1] >= p[0], "{at}: {p:?}");
                    for i in 0..3 {
                        assert!(p[i] >= previous[i], "{at}: {p:?} after {previous:?}");
                    }
                    previous = p;
                    let no_term = |complex| DegreeRule {
                        complex,
                        ..DegreeRule::CH4_8B
                    };
                    for complex in [ComplexDegrees::Larger, ComplexDegrees::Tightened] {
                        assert_eq!(no_term(complex).degree_for(&k, a, a0, epsilon), p[0]);
                    }
                }
            }
        }
    }
}

/// Complex k's degrees by hand (Helmholtz CH5.1b): k = 100 + 10i on the unit cube's level 3
/// (a = √3/16, Re(k) a ≈ 10.83, Im(k) a ≈ 1.083; a₀ = √3/2, Im(k) a₀ ≈ 8.66) at ε = 10⁻⁶: ε_l =
/// 10⁻⁶ e^{0.1083} / 4.330 ≈ 2.57·10⁻⁷. Re(k) a gives 22 (the module's example); Yukawa's plateau at
/// ε_l ⌈0.30 · 6.59² + 0.25 · 6.59 + 2.60⌉ = 18, so `Larger` 22; the branch at ε_l, ⌈21.62⌉ + 1 =
/// 23, `Tightened`; the default's term, 25. Through `Degrees::resolve_with`, which reads a₀ from
/// the domain.
#[test]
fn complex_degrees_by_hand() {
    let k = Wavenumber::new(100.0, 10.0).unwrap();
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    let resolve = |complex| {
        Degrees::Tolerance(1e-6)
            .resolve_with(
                &DegreeRule {
                    complex,
                    ..DegreeRule::CALIBRATED
                },
                &k,
                &domain,
                4,
            )
            .unwrap()
    };
    assert_eq!(resolve(ComplexDegrees::RealPart)[3], 22);
    assert_eq!(resolve(ComplexDegrees::Larger)[3], 22);
    assert_eq!(resolve(ComplexDegrees::Tightened)[3], 23);
    // CH5.1b's term: c Im(k) a₀ = 12 · 8.66 ≈ 103.9, capped at 100, so ε_l = 10⁻⁶ e^{0.1083} /
    // 100 ≈ 1.114·10⁻⁸: the plateau ⌈0.30 · 7.953² + 0.25 · 7.953 + 2.60⌉ = ⌈23.56⌉ = 24, the
    // branch capped ⌈10.83 + 0.82 (ln 1/ε_l)^{2/3} 10.83^{1/3}⌉ + 1 = ⌈23.43⌉ + 1 = 25.
    let scaled = resolve(ComplexDegrees::Scaled(CH5_1B_COMPLEX));
    assert_eq!(scaled[3], 25);
    // CH5.4b2's term (the default until CH2.3h) is the same here: its field-norm part
    // min(e^{Im kD}, |k|D/2) = min(22026, 50.25) lies below the ramp's 100.
    assert_eq!(resolve(ComplexDegrees::Scaled(CH5_4B_COMPLEX)), scaled);
    assert_eq!(
        Degrees::Tolerance(1e-6)
            .resolve_with(&DegreeRule::CH5_4B, &k, &domain, 4)
            .unwrap(),
        scaled
    );
    // The default since CH2.3h, the field-norm part alone: S = 50.25.
    assert_eq!(
        Degrees::Tolerance(1e-6).resolve(&k, &domain, 4).unwrap(),
        resolve(ComplexDegrees::Scaled(CH2_3H_COMPLEX))
    );
}

/// A complex-k term by hand and `ComplexDegrees::Scaled` (Helmholtz CH5.1b): ε_l = ε min(1,
/// exp(c₂ Im(k) a) / min(F, max(1, c Im(k) a₀))); the rule at ε_l on complex k, with or without the
/// rule's Yukawa term; real k and Yukawa unchanged; the degree never falls as ε falls.
#[test]
fn a_complex_term_by_hand() {
    let term = ComplexTerm {
        scale: 10.0,
        damping: 0.1,
        cap: 100.0,
        norm: None,
    };
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-15 * b;
    // c Im(k) a₀ ≤ 1: ε; 5: ε / 5; 50: ε / 50; 500, capped: ε / 100; |k| a₀ not read.
    for abs_a0 in [0.1, 1e3, 1e6] {
        assert_eq!(term.tolerance(0.0, 0.1, abs_a0, 1e-6), 1e-6);
        assert!(close(term.tolerance(0.0, 0.5, abs_a0, 1e-6), 2e-7));
        assert!(close(term.tolerance(0.0, 5.0, abs_a0, 1e-6), 2e-8));
        assert!(close(term.tolerance(0.0, 50.0, abs_a0, 1e-6), 1e-8));
        // The level's damping loosens it: e^{0.1 · 10} / 100.
        assert!(close(
            term.tolerance(10.0, 50.0, abs_a0, 1e-6),
            1e-8 * 1f64.exp()
        ));
        assert_eq!(term.tolerance(50.0, 50.0, abs_a0, 1e-6), 1e-6);
    }
    for yukawa in [None, Some(CH2_3D2_YUKAWA)] {
        let rule = DegreeRule {
            yukawa,
            complex: ComplexDegrees::Scaled(term),
            ..DegreeRule::CALIBRATED
        };
        let base = DegreeRule {
            yukawa,
            ..DegreeRule::CH2_3D2
        };
        // k = 100 + 10i on the unit cube's level 3 (Re(k) a ≈ 10.83, Im(k) a ≈ 1.083, Im(k) a₀ ≈
        // 8.66, capped at 100 → 86.6): ε_l = 10⁻⁶ e^{0.1083} / 86.6 ≈ 1.29·10⁻⁸.
        let k = Wavenumber::new(100.0, 10.0).unwrap();
        let (a, a0) = (3f64.sqrt() / 16.0, 3f64.sqrt() / 2.0);
        let tolerance = term.tolerance(10.0 * a, 10.0 * a0, 101f64.sqrt() * 10.0 * a0, 1e-6);
        assert!(close(
            tolerance,
            1e-6 * (0.1 * 10.0 * a).exp() / (100.0 * a0)
        ));
        assert_eq!(
            rule.degree_for(&k, a, a0, 1e-6),
            base.degree(100.0 * a, tolerance)
        );
        assert!(rule.degree_for(&k, a, a0, 1e-6) > base.degree_for(&k, a, a0, 1e-6));
        for (re, im) in [(1.0, 0.0), (0.0, 1.0)] {
            let k = Wavenumber::new(re, im).unwrap();
            for epsilon in EPSILONS {
                for (a, a0) in [(0.3, 30.0), (4.0, 500.0)] {
                    assert_eq!(
                        rule.degree_for(&k, a, a0, epsilon),
                        base.degree_for(&k, a, a0, epsilon)
                    );
                }
            }
        }
        for im in [0.01, 0.1, 1.0, 3.0] {
            let k = Wavenumber::new(1.0, im).unwrap();
            for (a, a0) in [(0.3, 30.0), (4.0, 500.0), (60.0, 500.0)] {
                let mut previous = 0;
                for d in 0..=50 {
                    let epsilon = 1e-3 * 10f64.powf(-(d as f64) / 10.0);
                    let p = rule.degree_for(&k, a, a0, epsilon);
                    assert!(p >= previous && p >= base.degree_for(&k, a, a0, epsilon));
                    previous = p;
                }
            }
        }
    }
}

/// The field-norm part of a complex-k term by hand (Helmholtz CH5.4a): S = max(ramp, min(e^{s Im(k) a₀},
/// n |k| a₀)), at least 1; [`FieldNorm::MODEL`] is min(e^{Im kD}, |k|D/2) with a₀ = D √3/2.
#[test]
fn a_field_norm_term_by_hand() {
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-14 * b;
    let (s, n) = (2.0 / 3f64.sqrt(), 1.0 / 3f64.sqrt());
    assert!(close(FieldNorm::MODEL.rate, s) && close(FieldNorm::MODEL.size, n));
    let norm = FieldNorm::MODEL;
    let a0 = 3f64.sqrt() / 2.0;
    // The model in kD: Im kD = 7, Re kD = 500 → min(e^7, |k|D/2) = min(1096.6, 250.02) = 250.02;
    // Im kD = 3 → e^3 = 20.09; Im kD = 0.1 at Re kD = 1 → 1 (floored).
    let at = |re_kd: f64, im_kd: f64| norm.scale_at(im_kd * a0, re_kd.hypot(im_kd) * a0);
    assert!(close(at(500.0, 7.0), 500f64.hypot(7.0) / 2.0));
    assert!(close(at(500.0, 3.0), 3f64.exp()));
    assert!(close(at(30.0, 10.0), 30f64.hypot(10.0) / 2.0));
    assert_eq!(at(1.0, 0.0), 1.0);
    assert_eq!(at(1.0, 1e-3), 1.0);
    // With the ramp min(100, 12 Im(k) a₀): S the larger.
    let term = ComplexTerm {
        norm: Some(norm),
        ..CH5_1B_COMPLEX
    };
    let ramp = |im_kd: f64| (12.0 * im_kd * a0).clamp(1.0, 100.0);
    for (re_kd, im_kd) in [
        (500.0, 1.0),
        (500.0, 3.0),
        (500.0, 4.0),
        (500.0, 7.0),
        (500.0, 10.0),
        (500.0, 300.0),
        (100.0, 7.0),
        (100.0, 10.0),
        (30.0, 1000.0),
    ] {
        let (im_a0, abs_a0) = (im_kd * a0, f64::hypot(re_kd, im_kd) * a0);
        let expected = ramp(im_kd).max(at(re_kd, im_kd));
        assert!(
            close(term.scale_at(im_a0, abs_a0), expected),
            "{re_kd} + {im_kd}i"
        );
        assert!(close(CH5_1B_COMPLEX.scale_at(im_a0, abs_a0), ramp(im_kd)));
        for im_a in [0.0, 0.5 * im_a0, im_a0] {
            let tolerance = term.tolerance(im_a, im_a0, abs_a0, 1e-6);
            assert!(close(
                tolerance,
                1e-6 * ((0.1 * im_a).exp() / expected).min(1.0)
            ));
            assert!(tolerance <= CH5_1B_COMPLEX.tolerance(im_a, im_a0, abs_a0, 1e-6));
        }
    }
    // Which part binds: the ramp at Im kD = 1 (10.4 against e = 2.72), the exponential at Im kD = 4
    // and Re kD = 500 (54.6 against 41.6), |k|D/2 at Im kD = 7 (250 against the ramp's 72.7), the ramp
    // at Im kD = 10 and Re kD = 100 (100 against 50.2).
    assert!(close(term.scale_at(a0, 500f64.hypot(1.0) * a0), 12.0 * a0));
    assert!(close(
        term.scale_at(4.0 * a0, 500f64.hypot(4.0) * a0),
        4f64.exp()
    ));
    assert!(close(
        term.scale_at(7.0 * a0, 500f64.hypot(7.0) * a0),
        500f64.hypot(7.0) / 2.0
    ));
    assert!(close(
        term.scale_at(10.0 * a0, 100f64.hypot(10.0) * a0),
        100.0
    ));
}

/// Complex k's degrees under a term with the field-norm part (Helmholtz CH5.4a): at least
/// `CH5_1B_COMPLEX`'s on every level, ε and k; equal on real k and on Yukawa; never falling as ε falls;
/// and through `Degrees::resolve_with` on the unit cube, k = 500 + 7i, ε = 10⁻⁵, by hand on level 4.
#[test]
fn complex_degrees_with_the_field_norm() {
    let norm = DegreeRule {
        complex: ComplexDegrees::Scaled(ComplexTerm {
            norm: Some(FieldNorm::MODEL),
            ..CH5_1B_COMPLEX
        }),
        ..DegreeRule::CH5_1B
    };
    let ramp = DegreeRule::CH5_1B;
    for (re, im) in [(1.0, 0.0), (0.0, 1.0), (0.0, 30.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        for (a, a0) in [(0.3, 30.0), (4.0, 500.0), (60.0, 500.0)] {
            for epsilon in EPSILONS {
                assert_eq!(
                    norm.degree_for(&k, a, a0, epsilon),
                    ramp.degree_for(&k, a, a0, epsilon)
                );
            }
        }
    }
    for (re, im) in [
        (1.0, 0.003),
        (1.0, 0.01),
        (1.0, 0.02),
        (1.0, 0.1),
        (0.1, 2.0),
    ] {
        let k = Wavenumber::new(re, im).unwrap();
        for a0 in [0.5, 30.0, 500.0] {
            for a in [a0 / 64.0, a0 / 8.0, a0 / 4.0] {
                let mut previous = 0;
                for d in 0..=50 {
                    let epsilon = 1e-3 * 10f64.powf(-(d as f64) / 10.0);
                    let p = norm.degree_for(&k, a, a0, epsilon);
                    let at = format!("k = {re} + {im}i, a = {a}, a₀ = {a0}, ε = {epsilon:e}");
                    assert!(p >= ramp.degree_for(&k, a, a0, epsilon), "{at}");
                    assert!(p >= previous, "{at}: {p} after {previous}");
                    previous = p;
                }
            }
        }
    }
    // k = 500 + 7i on the unit cube (a₀ = √3/2): S = |k|D/2 = 250.02 (the ramp's 72.75); level 4,
    // a = √3/32, Re(k) a ≈ 27.06, Im(k) a ≈ 0.3789, ε_l = 10⁻⁵ e^{0.03789} / 250.02 ≈ 4.155·10⁻⁸.
    let k = Wavenumber::new(500.0, 7.0).unwrap();
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    let (a, a0) = (3f64.sqrt() / 32.0, 3f64.sqrt() / 2.0);
    let epsilon_l = 1e-5 * (0.1 * 7.0 * a).exp() / (500f64.hypot(7.0) / 2.0);
    let by_hand = DegreeRule::CH4_8B.degree(500.0 * a, epsilon_l);
    let degrees = Degrees::Tolerance(1e-5)
        .resolve_with(&norm, &k, &domain, 6)
        .unwrap();
    assert_eq!(degrees[4], by_hand);
    assert_eq!(norm.degree_for(&k, a, a0, 1e-5), by_hand);
    let before = Degrees::Tolerance(1e-5)
        .resolve_with(&DegreeRule::CH5_1B, &k, &domain, 6)
        .unwrap();
    assert!(degrees.iter().zip(&before).all(|(p, q)| p >= q));
    assert!(degrees[4] > before[4]);
    // The default from Helmholtz CH5.4b2 to CH2.3h is this rule.
    assert_eq!(norm, DegreeRule::CH5_4B);
    assert_eq!(
        Degrees::Tolerance(1e-5)
            .resolve_with(&DegreeRule::CH5_4B, &k, &domain, 6)
            .unwrap(),
        degrees
    );
}

/// The default's complex-k term (Helmholtz CH5.4b2, [`CH5_4B_COMPLEX`]) by hand on the unit cube
/// (a₀ = √3/2, D = 1): S = max(min(100, 12 Im(k) a₀), min(e^{Im kD}, |k|D/2)) at both sides of its
/// crossings (the ramp against e^{Im kD} near Im kD ≈ 3.65; e^{Im kD} against |k|D/2; the ramp's
/// cap against |k|D/2 at strong damping); below the first crossing the default's degrees are
/// CH5.1b's on every level and ε, above it at least theirs.
#[test]
fn the_default_complex_term() {
    let a0 = 3f64.sqrt() / 2.0;
    let s = |re: f64, im: f64| CH5_4B_COMPLEX.scale_at(im * a0, re.hypot(im) * a0);
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b;
    // Im kD = 3.6: the ramp 12 · 3.6 a₀ = 37.41 against e^{3.6} = 36.60: the ramp.
    assert!(close(s(500.0, 3.6), 12.0 * 3.6 * a0));
    // Im kD = 3.7: e^{3.7} = 40.45 against the ramp's 38.45.
    assert!(close(s(500.0, 3.7), 3.7f64.exp()));
    // Re kD = 500: e^{5} = 148.4 below |k|D/2 = 250.02; e^{6} = 403.4 above it.
    assert!(close(s(500.0, 5.0), 5f64.exp()));
    assert!(close(s(500.0, 6.0), 500f64.hypot(6.0) / 2.0));
    // Strong damping, 30 + 1000i: |k|D/2 = 500.2, past the ramp's cap; 30 + 100i: 52.2, below it.
    assert!(close(s(30.0, 1000.0), 30f64.hypot(1000.0) / 2.0));
    assert!(close(s(30.0, 100.0), 100.0));
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    // `None`: CH5.4b2's rule, the default this test was written for (until CH2.3h).
    let resolve = |rule: Option<&DegreeRule>, k: &Wavenumber, epsilon: f64| {
        Degrees::Tolerance(epsilon)
            .resolve_with(rule.unwrap_or(&DegreeRule::CH5_4B), k, &domain, 7)
            .unwrap()
    };
    for (re, im) in [(100.0, 1.0), (500.0, 2.0), (30.0, 0.5), (500.0, 3.5)] {
        let k = Wavenumber::new(re, im).unwrap();
        for epsilon in EPSILONS {
            assert_eq!(
                resolve(None, &k, epsilon),
                resolve(Some(&DegreeRule::CH5_1B), &k, epsilon),
                "{re} + {im}i, ε = {epsilon:e}"
            );
        }
    }
    let mut higher = 0;
    for (re, im) in [(100.0, 4.0), (500.0, 7.0), (300.0, 30.0), (30.0, 1000.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        for epsilon in EPSILONS {
            let new = resolve(None, &k, epsilon);
            let old = resolve(Some(&DegreeRule::CH5_1B), &k, epsilon);
            assert!(
                new.iter().zip(&old).all(|(p, q)| p >= q),
                "{re} + {im}i, ε = {epsilon:e}: {new:?} against {old:?}"
            );
            higher += usize::from(new != old);
        }
    }
    assert!(higher > 0);
}

/// The rules whose level tolerances the tests below compare: the default, the superseded ones, the
/// complex-k alternatives of Helmholtz CH5.1b (`Larger`, `Tightened`) and a rule without a term.
fn tolerance_rules() -> Vec<(&'static str, DegreeRule)> {
    vec![
        ("CALIBRATED", DegreeRule::CALIBRATED),
        ("CH5_1B", DegreeRule::CH5_1B),
        ("CH2_3D2", DegreeRule::CH2_3D2),
        ("CH4_8B", DegreeRule::CH4_8B),
        (
            "Larger",
            DegreeRule {
                complex: ComplexDegrees::Larger,
                ..DegreeRule::CH2_3D2
            },
        ),
        (
            "Tightened",
            DegreeRule {
                complex: ComplexDegrees::Tightened,
                ..DegreeRule::CH2_3D2
            },
        ),
    ]
}

/// Real, damped and strongly damped complex k, and Yukawa.
const TOLERANCE_KS: [(f64, f64); 7] = [
    (100.0, 0.0),
    (100.0, 2.0),
    (300.0, 30.0),
    (30.0, 400.0),
    (0.0, 30.0),
    (0.0, 300.0),
    (0.0, 0.5),
];

/// Dyadic domains (sides 1 and 2⁻⁸) and others (0.73, 3.1·10⁻³, 517).
const TOLERANCE_SIDES: [f64; 5] = [1.0, 0.00390625, 0.73, 3.1e-3, 517.0];

/// The level tolerance derived once (Helmholtz CHA.7f; review 2026-12-08, L12):
/// `Degrees::resolve_levels` gives `resolve_with`'s degrees and the tolerances
/// `DegreeRule::level_tolerances` gives, ε_l the tolerance each degree meets: on complex k under
/// `ComplexDegrees::Scaled` the degree is `degree(Re(k) a, ε_l)`, on Yukawa with a term
/// `plateau(ε_l)`; real k, a rule without the term, and complex k under `RealPart`, `Larger` and
/// `Tightened` have ε_l = ε on every level. Named degrees have no tolerances.
#[test]
fn the_level_tolerance_is_the_degrees() {
    let nlevels = 8;
    let mut tightened = 0;
    for side in TOLERANCE_SIDES {
        let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, side, side, side])).unwrap();
        let a = |l: usize| 3f64.sqrt() * radius(l, &domain);
        for (re, im) in TOLERANCE_KS {
            // k in the domain's units, so that k r₀ is the same on every side.
            let k = Wavenumber::new(re / side, im / side).unwrap();
            for (name, rule) in tolerance_rules() {
                for epsilon in [1e-3, 1e-6, 1e-8] {
                    let case = format!("{name}, side {side}, k ({re} + {im}i)/side, ε {epsilon:e}");
                    let degrees = Degrees::Tolerance(epsilon);
                    let levels = degrees.resolve_levels(&rule, &k, &domain, nlevels).unwrap();
                    assert_eq!(
                        levels.degrees,
                        degrees.resolve_with(&rule, &k, &domain, nlevels).unwrap(),
                        "{case}"
                    );
                    let tolerances = levels.tolerances.expect("a tolerance");
                    assert_eq!(
                        tolerances,
                        rule.level_tolerances(&k, &domain, nlevels, epsilon),
                        "{case}"
                    );
                    assert_eq!(tolerances.epsilon(), epsilon, "{case}");
                    assert_eq!(tolerances.levels().len(), nlevels, "{case}");
                    let x = |l: usize| k.re() * a(l);
                    let scaled = matches!(rule.complex, ComplexDegrees::Scaled(_));
                    for l in 2..nlevels {
                        let (p, e_l) = (levels.degrees[l], tolerances.level(l));
                        match k.kind() {
                            WavenumberKind::Complex if scaled => {
                                assert_eq!(p, rule.degree(x(l), e_l), "{case}, level {l}")
                            }
                            WavenumberKind::Yukawa if rule.yukawa.is_some() => {
                                assert_eq!(p, rule.plateau(e_l), "{case}, level {l}")
                            }
                            _ => assert_eq!(e_l, epsilon, "{case}, level {l}"),
                        }
                        assert!(e_l > 0.0 && e_l <= epsilon, "{case}, level {l}: {e_l:e}");
                        tightened += usize::from(e_l < epsilon);
                    }
                }
            }
        }
    }
    assert!(tightened > 0, "no term tightened a level");
    let named = Degrees::PerLevel(vec![0, 0, 4, 5, 6])
        .resolve_levels(
            &DegreeRule::CALIBRATED,
            &Wavenumber::new(0.0, 30.0).unwrap(),
            &Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap(),
            5,
        )
        .unwrap();
    assert_eq!(named.degrees, [0, 0, 4, 5, 6]);
    assert_eq!(named.tolerances, None);
}

/// The second derivation that Helmholtz CHA.7f removed (`operator::term_tolerance` until then): from
/// k̂₀ = k r₀ (`HelmholtzOperator::new`'s `k_root`) with its own √3 and 2⁻ˡ, the operator's Yukawa term
/// on Yukawa and its complex-k term (`ComplexDegrees::term`) on complex k, else ε.
fn removed_term_tolerance(rule: &DegreeRule, k: &Wavenumber, r0: f64, l: usize, e: f64) -> f64 {
    let (re, im) = (k.re() * r0, k.im() * r0);
    let im_a0 = 3f64.sqrt() * im;
    let im_a = im_a0 * (0.5f64).powi(l as i32);
    match (&rule.yukawa, rule.complex.term()) {
        (Some(term), _) if re == 0.0 && im > 0.0 => term.tolerance(im_a, im_a0, e),
        (_, Some(term)) if re > 0.0 && im > 0.0 => {
            term.tolerance(im_a, im_a0, 3f64.sqrt() * re.hypot(im), e)
        }
        _ => e,
    }
}

/// The one derivation against the removed one (Helmholtz CHA.7f): bit for bit on the dyadic
/// domains, where the two orders of the products round alike; elsewhere they may differ in the last
/// bits (the arguments Im(k) (√3 r_l) against √3 (Im(k) r₀) 2⁻ˡ), within 8 ulps of ε_l here (3 at
/// CHA.7f), which this test prints. Every reader of ε_l is a discrete choice (a precision by
/// thresholds, a degree by a ceiling, a class by a bound), so such a difference moves an output
/// only at a tie; CHA.7f's checksums against `main` showed none (docs/helmholtz/tasks/CHA.7f.md).
#[test]
fn the_level_tolerance_against_the_removed_derivation() {
    let nlevels = 8;
    let (mut differ, mut compared, mut worst) = (0usize, 0usize, 0u64);
    for side in TOLERANCE_SIDES {
        let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, side, side, side])).unwrap();
        let dyadic = side.log2().fract() == 0.0;
        for (re, im) in TOLERANCE_KS {
            let k = Wavenumber::new(re / side, im / side).unwrap();
            for (name, rule) in tolerance_rules() {
                for epsilon in [1e-3, 1e-6, 1e-8] {
                    let tolerances = rule.level_tolerances(&k, &domain, nlevels, epsilon);
                    for l in 0..nlevels {
                        let old = removed_term_tolerance(&rule, &k, radius(0, &domain), l, epsilon);
                        let new = tolerances.level(l);
                        let ulps = old.to_bits().abs_diff(new.to_bits());
                        let case = format!(
                            "{name}, side {side}, k ({re} + {im}i)/side, ε {epsilon:e}, level {l}"
                        );
                        if dyadic {
                            assert_eq!(new.to_bits(), old.to_bits(), "{case}");
                        }
                        assert!(ulps <= 8, "{case}: {new:e} against {old:e}");
                        compared += 1;
                        differ += usize::from(ulps > 0);
                        worst = worst.max(ulps);
                    }
                }
            }
        }
    }
    println!(
        "level tolerances: {differ} of {compared} differ from the removed derivation, at most {worst} ulps"
    );
}

/// A rule with every field named (Helmholtz CHA.5a's pinning test).
#[allow(clippy::too_many_arguments)]
fn rule_of(
    [gamma, alpha, beta, c, a, b, d]: [f64; 7],
    cap: Option<f64>,
    margin: usize,
    yukawa: Option<YukawaTerm>,
    complex: ComplexDegrees,
) -> DegreeRule {
    DegreeRule {
        gamma,
        alpha,
        beta,
        c,
        a,
        b,
        d,
        cap,
        margin,
        yukawa,
        complex,
        potentials: PotentialDegrees::Terms,
        sparse: None,
    }
}

/// Every named rule and complex-k term equal, field by field, to its values before Helmholtz CHA.5a wrote
/// `CALIBRATED` and `CH5_4B_COMPLEX` in literals and derived the history from them: the default's
/// degrees and every superseded rule's stay bit for bit.
#[test]
fn the_named_rules_keep_their_fields() {
    let plateau_branch = [0.30, 0.25, 2.60, 2.00, -0.55, -4.66, 2.0];
    let real = ComplexDegrees::RealPart;
    let ch5_1b = ComplexTerm {
        scale: 12.0,
        damping: 0.10,
        cap: 100.0,
        norm: None,
    };
    let ch5_4b = ComplexTerm {
        norm: Some(FieldNorm::MODEL),
        ..ch5_1b
    };
    assert_eq!(CH5_1B_COMPLEX, ch5_1b);
    assert_eq!(CH5_4B_COMPLEX, ch5_4b);
    let ch2_3d2_yukawa = YukawaTerm {
        scale: 0.5,
        damping: 0.10,
    };
    let ch2_3d1_yukawa = YukawaTerm {
        scale: 0.5,
        damping: 0.15,
    };
    assert_eq!(CH2_3D2_YUKAWA, ch2_3d2_yukawa);
    assert_eq!(CH2_3D1_YUKAWA, ch2_3d1_yukawa);
    let ch2_3i_sparse = SparseLeaves {
        reference: 3.3,
        exponent: 2.5,
        volume_growth: None,
    };
    assert_eq!(CH2_3I_SPARSE, ch2_3i_sparse);
    let ch2_3k_sparse = SparseLeaves {
        reference: 3.3,
        exponent: 2.5,
        volume_growth: Some(6.0),
    };
    assert_eq!(CH2_3K_SPARSE, ch2_3k_sparse);
    assert_eq!(TreeShape::WELL_FILLED, 4);
    assert_eq!(TreeShape::FIRST_LEVEL, 3);
    let cases = [
        (
            "CH3_3",
            DegreeRule::CH3_3,
            rule_of([0.30, 0.25, 2.60, 0.80, 0.0, 0.0, 0.0], None, 0, None, real),
        ),
        (
            "CH4_3C2",
            DegreeRule::CH4_3C2,
            rule_of(
                [0.30, 0.25, 2.60, 2.30, -0.75, -5.73, 5.0],
                Some(0.80),
                0,
                None,
                real,
            ),
        ),
        (
            "CH4_3C3",
            DegreeRule::CH4_3C3,
            rule_of(plateau_branch, Some(0.82), 0, None, real),
        ),
        (
            "CH4_8B",
            DegreeRule::CH4_8B,
            rule_of(plateau_branch, Some(0.82), 1, None, real),
        ),
        (
            "CH2_3D1",
            DegreeRule::CH2_3D1,
            rule_of(plateau_branch, Some(0.82), 1, Some(ch2_3d1_yukawa), real),
        ),
        (
            "CH2_3D2",
            DegreeRule::CH2_3D2,
            rule_of(plateau_branch, Some(0.82), 1, Some(ch2_3d2_yukawa), real),
        ),
        (
            "CH5_1B",
            DegreeRule::CH5_1B,
            rule_of(
                plateau_branch,
                Some(0.82),
                1,
                Some(ch2_3d2_yukawa),
                ComplexDegrees::Scaled(ch5_1b),
            ),
        ),
        (
            "CH5_4B",
            DegreeRule::CH5_4B,
            rule_of(
                plateau_branch,
                Some(0.82),
                1,
                Some(ch2_3d2_yukawa),
                ComplexDegrees::Scaled(ch5_4b),
            ),
        ),
        (
            "CH2_3H",
            DegreeRule::CH2_3H,
            DegreeRule {
                potentials: PotentialDegrees::Plateau,
                ..rule_of(
                    plateau_branch,
                    Some(0.82),
                    1,
                    Some(ch2_3d2_yukawa),
                    ComplexDegrees::Scaled(ComplexTerm { cap: 1.0, ..ch5_4b }),
                )
            },
        ),
        (
            "CH2_3I",
            DegreeRule::CH2_3I,
            DegreeRule {
                potentials: PotentialDegrees::Plateau,
                sparse: Some(ch2_3i_sparse),
                ..rule_of(
                    plateau_branch,
                    Some(0.82),
                    1,
                    Some(ch2_3d2_yukawa),
                    ComplexDegrees::Scaled(ComplexTerm { cap: 1.0, ..ch5_4b }),
                )
            },
        ),
        (
            "CALIBRATED",
            DegreeRule::CALIBRATED,
            DegreeRule {
                potentials: PotentialDegrees::Plateau,
                sparse: Some(ch2_3k_sparse),
                ..rule_of(
                    plateau_branch,
                    Some(0.82),
                    1,
                    Some(ch2_3d2_yukawa),
                    ComplexDegrees::Scaled(ComplexTerm { cap: 1.0, ..ch5_4b }),
                )
            },
        ),
    ];
    for (name, rule, fields) in cases {
        assert_eq!(rule, fields, "{name}");
    }
}

/// Helmholtz CH2.3h: the degrees of a build without gradients. With gradients every rule is itself;
/// without, `Plateau` drops both terms (Yukawa on the plateau at ε, complex k at Re(k) a and ε),
/// `FieldNorm` drops Yukawa's and complex k's ramp, `Terms` keeps both; real k never changes. The
/// rule `for_outputs` gives reads the terms alike with and without gradients.
#[test]
fn the_degrees_without_gradients() {
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    let a0 = 3f64.sqrt() * radius(0, &domain);
    let yukawa = Wavenumber::new(0.0, 300.0).unwrap();
    let complex = Wavenumber::new(300.0, 1.0).unwrap();
    let real = Wavenumber::new(300.0, 0.0).unwrap();
    for rule in [
        DegreeRule::CALIBRATED,
        DegreeRule::CH5_4B,
        DegreeRule::CH2_3H_PLATEAU,
        DegreeRule::CH2_3H_FIELD_NORM,
        DegreeRule::CH2_3H_NORM,
    ] {
        assert_eq!(rule.for_outputs(true), rule);
        let potentials = rule.for_outputs(false);
        assert_eq!(potentials.potentials, PotentialDegrees::Terms);
        assert_eq!(potentials.for_outputs(false), potentials);
        assert_eq!(potentials.for_outputs(true), potentials);
    }
    assert_eq!(DegreeRule::CH5_4B.for_outputs(false), DegreeRule::CH5_4B);
    assert_eq!(
        DegreeRule::CH2_3H_PLATEAU.for_outputs(false),
        DegreeRule::CH4_8B
    );
    assert_eq!(
        DegreeRule::CH2_3H_FIELD_NORM.for_outputs(false),
        DegreeRule {
            yukawa: None,
            complex: ComplexDegrees::Scaled(CH2_3H_COMPLEX),
            ..DegreeRule::CH5_4B
        }
    );
    // The default since CH2.3h (group D's D-1): the plateau without gradients, CH4.8b's rule there.
    assert_eq!(DegreeRule::CALIBRATED.potentials, PotentialDegrees::Plateau);
    assert_eq!(
        DegreeRule::CALIBRATED.for_outputs(false),
        DegreeRule {
            sparse: Some(CH2_3K_SPARSE),
            ..DegreeRule::CH4_8B
        }
    );
    assert_eq!(
        DegreeRule::CALIBRATED
            .for_outputs(false)
            .for_leaves(TreeShape::points(1.0)),
        DegreeRule::CH4_8B,
        "without a term the factor changes nothing"
    );
    for l in 2..8 {
        let a = 3f64.sqrt() * radius(l, &domain);
        for epsilon in EPSILONS {
            for rule in [DegreeRule::CH2_3H_PLATEAU, DegreeRule::CH2_3H_FIELD_NORM] {
                let p = rule.for_outputs(false);
                // Yukawa: the plateau at ε, ε_l = ε, never above the term's degree.
                assert_eq!(p.degree_for(&yukawa, a, a0, epsilon), rule.plateau(epsilon));
                assert_eq!(p.level_tolerance(&yukawa, a, a0, epsilon), epsilon);
                assert!(rule.degree_for(&yukawa, a, a0, epsilon) >= rule.plateau(epsilon));
                // Real k: unchanged.
                assert_eq!(
                    p.degree_for(&real, a, a0, epsilon),
                    rule.degree_for(&real, a, a0, epsilon)
                );
                // Complex k: never above the rule's own degree.
                assert!(
                    p.degree_for(&complex, a, a0, epsilon)
                        <= rule.degree_for(&complex, a, a0, epsilon)
                );
            }
            // Complex k under `Plateau`: Re(k) a at ε.
            let p = DegreeRule::CH2_3H_PLATEAU.for_outputs(false);
            assert_eq!(
                p.degree_for(&complex, a, a0, epsilon),
                DegreeRule::CALIBRATED.degree(complex.re() * a, epsilon)
            );
            assert_eq!(p.level_tolerance(&complex, a, a0, epsilon), epsilon);
            // Complex k under `FieldNorm`: the field-norm part alone, min(e^{Im kD}, |k|D/2) at
            // least 1; at Im kD = 1 that is e (the ramp's 10.4 gone).
            let p = DegreeRule::CH2_3H_FIELD_NORM.for_outputs(false);
            let abs_a0 = complex.re().hypot(complex.im()) * a0;
            let want = CH5_4B_COMPLEX.without_ramp().tolerance(
                complex.im() * a,
                complex.im() * a0,
                abs_a0,
                epsilon,
            );
            assert_eq!(p.level_tolerance(&complex, a, a0, epsilon), want);
            let scale = CH2_3H_COMPLEX.scale_at(complex.im() * a0, abs_a0);
            assert!((scale - (complex.im() * a0 * FieldNorm::MODEL.rate).exp()).abs() < 1e-12);
        }
    }
    // The A23 candidate: the ramp's cap at 1, so the scale is the field-norm part alone.
    assert_eq!(
        CH2_3H_COMPLEX,
        ComplexTerm {
            cap: 1.0,
            ..CH5_4B_COMPLEX
        }
    );
    assert_eq!(
        DegreeRule::CH2_3H_NORM.complex,
        ComplexDegrees::Scaled(CH2_3H_COMPLEX)
    );
    for (im_a0, abs_a0) in [(0.5, 10.0), (2.0, 300.0), (50.0, 30.0)] {
        assert_eq!(
            CH2_3H_COMPLEX.scale_at(im_a0, abs_a0),
            FieldNorm::MODEL.scale_at(im_a0, abs_a0)
        );
    }
}

/// Helmholtz CH2.3i: Yukawa's term on trees sparser than its calibration's. The factor is 1 at and above
/// n_c (and without a count), max(1, n_c / n̄)^β below, never falling as n̄ falls; `for_leaves` multiplies
/// the term's scale by it on a rule with both, is its own `for_leaves`, gives the rule before CH2.3i
/// (`CH2_3H`) at n̄ ≥ n_c, leaves a rule without a term or a factor as it is (but the factor dropped), and
/// so a Yukawa degree never falls as the tree thins; real and complex k never change.
#[test]
fn the_term_on_sparse_trees() {
    let sparse = CH2_3I_SPARSE;
    let n_c = sparse.reference;
    assert_eq!(sparse.factor(n_c), 1.0);
    assert_eq!(sparse.factor(10.0 * n_c), 1.0);
    assert_eq!(sparse.factor(0.0), 1.0, "no count");
    let half = sparse.factor(n_c / 2.0);
    assert!((half - 2f64.powf(sparse.exponent)).abs() <= 1e-12 * half);
    let mut last = 1.0;
    for j in 1..=40 {
        let factor = sparse.factor(n_c * (1.0 - j as f64 / 41.0));
        assert!(factor >= last, "the factor fell as the tree thinned");
        last = factor;
    }
    let rule = DegreeRule::CALIBRATED;
    assert_eq!(rule.for_leaves(TreeShape::points(n_c)), DegreeRule::CH2_3H);
    assert_eq!(
        rule.for_leaves(TreeShape::points(100.0)),
        DegreeRule::CH2_3H
    );
    let thin = rule.for_leaves(TreeShape::points(1.0));
    let term = thin.yukawa.expect("a term");
    assert_eq!(term.damping, CH2_3D2_YUKAWA.damping);
    assert!((term.scale - CH2_3D2_YUKAWA.scale * sparse.factor(1.0)).abs() <= 1e-15 * term.scale);
    assert_eq!(thin.sparse, None);
    assert_eq!(
        thin.for_leaves(TreeShape::points(0.5)),
        thin,
        "its own for_leaves"
    );
    assert_eq!(
        DegreeRule::CH2_3H.for_leaves(TreeShape::points(1.0)),
        DegreeRule::CH2_3H,
        "no factor"
    );
    let no_term = DegreeRule {
        yukawa: None,
        ..rule
    };
    assert_eq!(
        no_term.for_leaves(TreeShape::points(1.0)),
        DegreeRule {
            sparse: None,
            ..no_term
        }
    );
    // Without gradients no term, so no factor either.
    assert_eq!(
        rule.for_outputs(false).for_leaves(TreeShape::points(1.0)),
        DegreeRule::CH2_3H.for_outputs(false)
    );
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    let a0 = 3f64.sqrt() * radius(0, &domain);
    let yukawa = Wavenumber::new(0.0, 1000.0).unwrap();
    for epsilon in [1e-3, 1e-6, 1e-8] {
        for l in 2..10 {
            let a = 3f64.sqrt() * radius(l, &domain);
            let mut last = 0;
            for mean in [64.0, 3.0, 2.0, 1.31, 1.0] {
                let p = rule
                    .for_leaves(TreeShape::points(mean))
                    .degree_for(&yukawa, a, a0, epsilon);
                assert!(p >= last, "level {l} at {epsilon:e}: {p} below {last}");
                last = p;
            }
        }
        for k in [
            Wavenumber::new(300.0, 0.0).unwrap(),
            Wavenumber::new(300.0, 1.0).unwrap(),
        ] {
            for l in 2..10 {
                let a = 3f64.sqrt() * radius(l, &domain);
                assert_eq!(
                    rule.for_leaves(TreeShape::points(1.0))
                        .degree_for(&k, a, a0, epsilon),
                    rule.degree_for(&k, a, a0, epsilon),
                    "{k:?} level {l} at {epsilon:e}"
                );
            }
        }
    }
}

/// Helmholtz CH2.3k: the factor on volume trees. `TreeShape::of_counts` reads the growth at the deepest level
/// whose occupied boxes hold at least n_g points on average (a uniform cube's 8, a sphere's about 4, none where
/// no level is so filled); `SparseLeaves::factor_on` drops the factor at a growth of g_c and above and keeps it
/// below and without a growth; the default's `for_leaves` of a sparse volume is the rule before CH2.3i
/// (`CH2_3H`) and of a sparse surface CH2.3i's; CH2.3i's own rule (`CH2_3I`) keeps the factor on both.
#[test]
fn the_factor_on_volume_trees() {
    // A uniform cube of 8⁵ points, one per leaf of level 5: levels 0–5 full.
    let cube_boxes: Vec<u64> = (0..6).map(|l| 8u64.pow(l)).collect();
    let cube_points = vec![8u64.pow(5); 6];
    let cube = TreeShape::of_counts(1.0, &cube_boxes, &cube_points);
    // Level 4 is the deepest with at least 4 points per box (8), so the growth is 8⁴ / 8³.
    assert_eq!(cube.growth, Some(8.0));
    assert_eq!(cube.mean_points, 1.0);
    // A surface: the occupied boxes grow by 4 from level 2, with 2·4⁶ points at level 6's leaves.
    let surface_boxes = [1u64, 8, 56, 224, 896, 3584, 14336];
    let surface_points = [28672u64; 7];
    let surface = TreeShape::of_counts(1.3, &surface_boxes, &surface_points);
    // Level 6 holds 2 per box, level 5 holds 8: the growth is read at level 5.
    assert_eq!(surface.growth, Some(4.0));
    // A tree whose every level holds fewer than n_g points per box, or a single level: no growth.
    assert_eq!(
        TreeShape::of_counts(1.0, &[1, 8, 64, 512], &[3, 3, 3, 3]).growth,
        None
    );
    // A small sphere filled only to level 2, where it occupies 56 of 64 boxes: no growth read there.
    assert_eq!(
        TreeShape::of_counts(1.1, &[1, 8, 56, 300], &[1000, 1000, 1000, 1000]).growth,
        None
    );
    // With 1,200 points level 3 holds 4 per box, and the growth is read there: 300 / 56.
    assert_eq!(
        TreeShape::of_counts(1.1, &[1, 8, 56, 300], &[1200, 1200, 1200, 1200]).growth,
        Some(300.0 / 56.0)
    );
    assert_eq!(TreeShape::of_counts(1.0, &[1], &[100]).growth, None);
    assert_eq!(TreeShape::of_counts(0.0, &[], &[]), TreeShape::points(0.0));

    let sparse = CH2_3K_SPARSE;
    let g_c = sparse.volume_growth.expect("a volume growth");
    let at = |growth| TreeShape {
        mean_points: 1.3,
        growth,
    };
    assert_eq!(sparse.factor_on(at(Some(g_c))), 1.0, "at g_c a volume");
    assert_eq!(sparse.factor_on(at(Some(8.0))), 1.0);
    assert_eq!(sparse.factor_on(at(Some(5.99))), sparse.factor(1.3));
    assert_eq!(
        sparse.factor_on(at(None)),
        sparse.factor(1.3),
        "no growth: a surface"
    );
    assert_eq!(
        CH2_3I_SPARSE.factor_on(at(Some(8.0))),
        CH2_3I_SPARSE.factor(1.3),
        "CH2.3i's factor reads no growth"
    );
    // A dense tree keeps the term as fitted whatever its growth.
    assert_eq!(
        sparse.factor_on(TreeShape {
            mean_points: 10.0,
            growth: Some(4.0)
        }),
        1.0
    );

    let rule = DegreeRule::CALIBRATED;
    assert_eq!(rule.for_leaves(cube), DegreeRule::CH2_3H);
    assert_eq!(
        rule.for_leaves(surface),
        DegreeRule::CH2_3I.for_leaves(surface)
    );
    assert_eq!(
        rule.for_leaves(surface),
        DegreeRule::CH2_3I.for_leaves(TreeShape::points(1.3))
    );
    assert_ne!(
        DegreeRule::CH2_3I.for_leaves(cube),
        DegreeRule::CH2_3H,
        "CH2.3i's rule raises a sparse volume"
    );
}
