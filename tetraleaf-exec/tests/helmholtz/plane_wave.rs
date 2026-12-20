//! The operator's exponential M2L (Helmholtz CH6.1d): each level's precision by the rule
//! and named, the levels it reports, and the pair body bit for bit the pair translation of
//! `tetraleaf_tables::helmholtz::plane_wave` along the direction merge and shift gives the
//! pair, for one and two multipole planes and two vectors; the split's setting (Helmholtz
//! CH6.2f); Auto's levels with waves (Helmholtz CH6.2h); the raised degrees (Helmholtz
//! CH6.1g) and where they apply (Helmholtz CH6.1h); Yukawa's levels and pair body (Helmholtz
//! CH2.1d2: one real plane per charge column in, one real local plane out); the M2L per level
//! before the tables (Helmholtz CH2.1d3c2, `planned_m2l`). The level call by merge and shift is
//! tested with the FMM in `tests/helmholtz_fmm.rs`.

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::rules::{
    AUTO_PLANE_WAVE_MAX_IM_KAPPA, CH2_3D2_YUKAWA, DEFAULT_DENSE_BUDGET, MIN_BUFFER_BOXES,
    auto_batched_max_degree, auto_plane_wave_min_degree, auto_yukawa_batched_max_degree,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, ComplexDegrees, ComplexTerm, DegreeRule, Densities, FieldNorm, HelmholtzM2l,
    HelmholtzOperator, LevelShape, LevelTolerances, OperatorError, PlaneWaveCounts,
    PlaneWavePrecision, PlaneWaveRaise, PlaneWaveSplit, Unbuilt, Wavenumber, Width, YukawaM2lCosts,
};
use tetraleaf_exec::operator::P2pChoice;
use tetraleaf_math::{Complex, Layout};
use tetraleaf_octree::{MortonKey, PhysicalBox, morton};
use tetraleaf_plan::operator::{FmmSizes, PairOperator};
use tetraleaf_simd::Isa;
use tetraleaf_tables::PlaneWaveTables;
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::merge::{
    MergeLevel, PlaneWaveM2l, plane_wave_degree, precision_for_tolerance, select,
};
use tetraleaf_tables::helmholtz::plane_wave::quadrature::RHO_MAX;
use tetraleaf_tables::parts::Serial;
use tetraleaf_tables::plane_wave::MergeGeometry;

use super::common::{Signed, SplitMix64};

use Precision::{Iprec1, Iprec2, Iprec3};

fn domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
}

/// A rule with the complex-k term `term` and no Yukawa term, whose levels' tolerances
/// (`DegreeRule::level_tolerances`) the builder would hand the operator (Helmholtz CHA.7f).
fn scaled(term: ComplexTerm) -> DegreeRule {
    DegreeRule {
        yukawa: None,
        complex: ComplexDegrees::Scaled(term),
        ..DegreeRule::CALIBRATED
    }
}

/// Degrees the rule gives waves without a tolerance, and one above them.
const DEGREES: [usize; 6] = [0, 0, 6, 10, 15, 22];

fn operator(
    k: Wavenumber,
    kind: ChargeKind,
    m: usize,
    precision: PlaneWavePrecision,
) -> HelmholtzOperator<f64> {
    let densities = Densities::new(k.kind(), kind, m);
    HelmholtzOperator::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_plane_wave_precision(precision)
        .with_m2l(HelmholtzM2l::PlaneWave, 0)
}

fn precisions(op: &HelmholtzOperator<f64>) -> Vec<Option<Precision>> {
    (0..op.nlevels())
        .map(|l| op.plane_wave_precision(l))
        .collect()
}

/// A source and a target on `level` whose offset is the V-list offset d.
fn pair(level: usize, d: usize) -> (MortonKey, MortonKey) {
    let offset = m2l_offsets()[d];
    let target = offset.map(|x| x.max(0) as usize);
    let source: [usize; 3] = core::array::from_fn(|a| (target[a] as i64 - offset[a]) as usize);
    let key = |i: [usize; 3]| morton::from_index_and_level(i, level);
    (key(source), key(target))
}

#[test]
fn the_rule_chooses_each_levels_precision() {
    // k̂₀ = k r₀ = 10, so κ_l = 20 · 2⁻ˡ lies in the tables on every level.
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let op = operator(k, ChargeKind::Complex, 1, PlaneWavePrecision::Rule);
    let want = [None, None, Some(Iprec2), Some(Iprec2), Some(Iprec2), None];
    assert_eq!(precisions(&op), want);
    assert_eq!(
        precisions(&op),
        select(Complex::new(10.0, 0.0), &DEGREES, None)
    );
    assert_eq!(op.m2l_choice(), HelmholtzM2l::PlaneWave);
    for (level, precision) in want.iter().enumerate().skip(2) {
        let on = match precision {
            Some(_) => HelmholtzM2l::PlaneWave,
            None => HelmholtzM2l::Rotation,
        };
        assert_eq!(op.m2l_on(level), on, "level {level}");
    }
    assert!(op.plane_wave_bytes() > 0);
    println!(
        "{:.1} MB for levels 2–4 and one scratch set",
        op.plane_wave_bytes() as f64 / 1e6
    );
    // Rotation holds nothing of it.
    let rotation = operator(k, ChargeKind::Complex, 1, PlaneWavePrecision::Rule)
        .with_m2l(HelmholtzM2l::Rotation, 0);
    assert_eq!(precisions(&rotation), [None; 6]);
    assert_eq!(rotation.plane_wave_bytes(), 0);
}

/// Yukawa (Helmholtz CH2.1d2): under PlaneWave the levels with waves by the same rule as for
/// real k (κ_l = iκ̂ w_l on the imaginary axis), a level of κ_l beyond Im κ = 12π on Rotation;
/// Auto on Yukawa with the waves too dear takes none, even from a smallest degree of 0 (it runs
/// Batched or Rotation, Helmholtz CH2.1d3a; its waves by the cost model since CH2.1d3b,
/// `yukawas_auto_waves_by_the_model`).
#[test]
fn yukawas_levels_with_waves() {
    let iprec2 = Some(Iprec2);
    // κ̂₀ = κ r₀ = 10: κ_l = 20i · 2⁻ˡ in the tables on every level.
    let k = Wavenumber::new(0.0, 20.0).unwrap();
    for kind in [ChargeKind::Real, ChargeKind::Complex] {
        let op = operator(k, kind, 1, PlaneWavePrecision::Rule);
        assert_eq!(
            precisions(&op),
            [None, None, iprec2, iprec2, iprec2, None],
            "{kind:?}"
        );
        assert_eq!(
            precisions(&op),
            select(Complex::new(0.0, 10.0), &DEGREES, None)
        );
        assert_eq!(op.m2l_on(2), HelmholtzM2l::PlaneWave);
        assert!(op.plane_wave_bytes() > 0);
    }
    // κ̂₀ = 100: κ₂ = 50i lies beyond the tables (Rotation), κ₃ = 25i in them.
    let strong = operator(
        Wavenumber::new(0.0, 200.0).unwrap(),
        ChargeKind::Real,
        1,
        PlaneWavePrecision::Rule,
    );
    assert_eq!(
        precisions(&strong),
        [None, None, None, iprec2, iprec2, None]
    );
    assert_eq!(strong.m2l_on(2), HelmholtzM2l::Rotation);
    // Auto with the waves too dear: no waves on Yukawa, even from degree 0.
    let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
    let auto = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_plane_wave_tolerance(Some(1e-6))
        .with_m2l_plane_wave_min_degree(Some(0))
        .with_yukawa_m2l_costs(Some(DEAR_WAVES))
        .with_m2l(HelmholtzM2l::Auto, 0);
    assert_eq!(precisions(&auto), [None; 6]);
    assert_eq!(auto.plane_wave_bytes(), 0);
    assert_eq!(auto.plane_wave_min_degree(), None);
    // Pruned levels take no waves (their M2L never runs), and no raised degree: levels 0–2
    // pruned, at 10⁻⁷, where the rule raises the levels with waves to max(p_l, 28).
    let raised = |pruned: usize| {
        let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
            .unwrap()
            .with_plane_wave_tolerance(Some(1e-7))
            .with_pruned_levels(pruned)
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
    };
    let (whole, pruned) = (raised(0), raised(3));
    let iprec3 = Some(Iprec3);
    assert_eq!(
        precisions(&whole),
        [None, None, iprec3, iprec3, iprec3, iprec3]
    );
    assert_eq!(
        precisions(&pruned),
        [None, None, None, iprec3, iprec3, iprec3]
    );
    assert_eq!(whole.degree(2), 28);
    assert_eq!(pruned.degree(2), DEGREES[2]);
    assert_eq!(
        (3..6).map(|l| pruned.degree(l)).collect::<Vec<_>>(),
        (3..6).map(|l| whole.degree(l)).collect::<Vec<_>>()
    );
    assert!(pruned.plane_wave_bytes() < whole.plane_wave_bytes());
}

/// Costs under which Auto's cost model on Yukawa keeps every candidate level's waves.
const FREE_WAVES: YukawaM2lCosts = YukawaM2lCosts {
    waves: [0.0; 3],
    rotation: [1.0; 3],
    batched: [1.0; 4],
};

/// Costs under which it keeps none.
const DEAR_WAVES: YukawaM2lCosts = YukawaM2lCosts {
    waves: [1e9; 3],
    rotation: [1.0; 3],
    batched: [1.0; 4],
};

/// Auto's waves on Yukawa by the cost model (Helmholtz CH2.1d3b): the candidates are PlaneWave's
/// rule's levels (precisions, raised degrees and translation degrees), every one kept at free
/// waves and none at dear ones (then CH2.1d3a's levels and degrees, those of Auto without waves);
/// named costs that split the levels by their wave counts, the model by hand on the operator's
/// shape (the uniform level's without the builder's), the waves' count each level's quadrature's;
/// the other M2L Batched to Yukawa's crossover, Rotation above it and on a sparse level (named
/// level shapes); either order of the setters; pruned levels none; f32 none; real k, real and
/// complex charges, no choice and the same levels under free and dear costs.
#[test]
fn yukawas_auto_waves_by_the_model() {
    // κ̂₀ = 10: κ_l = 20i · 2⁻ˡ in the tables on levels 2–5.
    let k = Wavenumber::new(0.0, 20.0).unwrap();
    let degrees = [0, 0, 6, 10, 15, 22];
    let build = |m2l: HelmholtzM2l, epsilon: f64, costs: Option<YukawaM2lCosts>| {
        let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees, false, 8)
            .unwrap()
            .with_plane_wave_tolerance(Some(epsilon))
            .with_yukawa_m2l_costs(costs)
            .with_m2l(m2l, 0)
    };
    let levels = |op: &HelmholtzOperator<f64>| {
        (0..op.nlevels())
            .map(|l| (op.m2l_on(l), op.degree(l), op.translation_degree(l)))
            .collect::<Vec<_>>()
    };
    for epsilon in [1e-6, 1e-7] {
        let plane_wave = build(HelmholtzM2l::PlaneWave, epsilon, None);
        let free = build(HelmholtzM2l::Auto, epsilon, Some(FREE_WAVES));
        let candidates: Vec<usize> = (2..6)
            .filter(|&l| plane_wave.plane_wave_precision(l).is_some())
            .collect();
        assert!(candidates.len() >= 3, "{epsilon:e}: {candidates:?}");
        assert_eq!(precisions(&free), precisions(&plane_wave), "{epsilon:e}");
        assert_eq!(levels(&free), levels(&plane_wave), "{epsilon:e}");
        // The cost model counted each candidate's quadrature, and the build took those counts
        // (Helmholtz CH4.7b2c); PlaneWave's operator counted none before its build.
        assert_eq!(free.plane_wave_counted_levels(), candidates, "{epsilon:e}");
        assert!(plane_wave.plane_wave_counted_levels().is_empty());
        // At 10⁻⁷ the waves are raised to 28 or more.
        if epsilon < 1e-6 {
            assert!(candidates.iter().all(|&l| free.degree(l) >= 28));
        }
        for (l, &degree) in degrees.iter().enumerate() {
            let choice = free.yukawa_wave_choice(l);
            assert_eq!(choice.is_some(), candidates.contains(&l), "level {l}");
            if let Some(c) = choice {
                assert!(c.taken);
                assert_eq!(c.waves, plane_wave.plane_wave_waves(l), "level {l}");
                assert_eq!(c.degree, plane_wave.degree(l));
                let other = if degree <= auto_yukawa_batched_max_degree(Isa::detect()) {
                    HelmholtzM2l::Batched
                } else {
                    HelmholtzM2l::Rotation
                };
                assert_eq!(c.other, other, "level {l}");
            }
        }
        // Dear waves: Auto without waves, level for level and degree for degree.
        let dear = build(HelmholtzM2l::Auto, epsilon, Some(DEAR_WAVES));
        let without = build(HelmholtzM2l::Auto, epsilon, None).with_auto_plane_wave(false);
        assert_eq!(precisions(&dear), [None; 6]);
        assert_eq!(levels(&dear), levels(&without), "{epsilon:e}");
        assert_eq!(dear.plane_wave_bytes(), 0);
        assert!(
            candidates
                .iter()
                .all(|&l| dear.yukawa_wave_choice(l).is_some_and(|c| !c.taken))
        );
        assert!(without.yukawa_wave_choice(2).is_none());
        // Either order of the setters.
        let after =
            build(HelmholtzM2l::Auto, epsilon, None).with_yukawa_m2l_costs(Some(FREE_WAVES));
        assert_eq!(levels(&after), levels(&free));
        assert_eq!(after.yukawa_m2l_costs(), FREE_WAVES);
    }
    // Named costs that split the candidates by their wave counts: the waves at c P W, Rotation
    // at P R (the crossover named 0, so Rotation everywhere), R between two levels' counts; at
    // 10⁻⁷ a level the model leaves runs at the degree given, not raised.
    for epsilon in [1e-6, 1e-7] {
        let base = build(HelmholtzM2l::Auto, epsilon, Some(FREE_WAVES));
        let mut counts: Vec<(usize, usize)> = (2..6)
            .filter_map(|l| base.yukawa_wave_choice(l).map(|c| (c.waves, l)))
            .collect();
        counts.sort();
        let (low, high) = (counts[0], counts[counts.len() - 1]);
        assert!(low.0 < high.0, "{epsilon:e}: {counts:?}");
        let split = YukawaM2lCosts {
            waves: [0.0, 0.0, 1.0],
            rotation: [0.0, (low.0 + high.0) as f64 / 2.0, 0.0],
            batched: [0.0; 4],
        };
        let named = build(HelmholtzM2l::Auto, epsilon, Some(split)).with_m2l_max_degree(Some(0));
        for &(waves, l) in &counts {
            let c = named.yukawa_wave_choice(l).unwrap();
            assert_eq!(c.other, HelmholtzM2l::Rotation);
            // The uniform level's shape: 8 targets, 1,512 pairs.
            assert_eq!(c.waves_cost, 1512.0 * waves as f64, "level {l}");
            assert_eq!(c.other_cost, 1512.0 * split.rotation[1], "level {l}");
            assert_eq!(c.taken, 2 * waves <= low.0 + high.0, "level {l}");
            assert_eq!(
                named.plane_wave_precision(l).is_some(),
                c.taken,
                "level {l}"
            );
            let degree = if c.taken { base.degree(l) } else { degrees[l] };
            assert_eq!(named.degree(l), degree, "{epsilon:e}, level {l}");
        }
        assert!(named.plane_wave_precision(low.1).is_some());
        assert!(named.plane_wave_precision(high.1).is_none());
        if epsilon < 1e-6 {
            assert!(named.degree(low.1) >= 28);
            assert!(base.degree(high.1) > degrees[high.1]);
        }
    }
    // Pruned levels are no candidates.
    let pruned = build(HelmholtzM2l::Auto, 1e-6, Some(FREE_WAVES)).with_pruned_levels(3);
    assert!((0..3).all(|l| pruned.yukawa_wave_choice(l).is_none()));
    assert!(pruned.yukawa_wave_choice(3).is_some_and(|c| c.taken));
    // f32: no waves, at degrees within f32's range (Helmholtz CH7.7: 22 on level 5 is refused, the
    // M2L tables as stored in f32 stop at 17 there).
    let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
    let refused = HelmholtzOperator::<f32>::new(k, densities, &domain(), &degrees, false, 8).err();
    assert!(
        matches!(refused, Some(OperatorError::Range(e)) if e.width == Width::F32),
        "{refused:?}"
    );
    let narrow: Vec<usize> = degrees.iter().map(|&d| d.min(17)).collect();
    let single = HelmholtzOperator::<f32>::new(k, densities, &domain(), &narrow, false, 8)
        .unwrap()
        .with_plane_wave_tolerance(Some(1e-6))
        .with_yukawa_m2l_costs(Some(FREE_WAVES))
        .with_m2l(HelmholtzM2l::Auto, 0);
    assert!((0..6).all(|l| single.plane_wave_precision(l).is_none()));
    assert!((0..6).all(|l| single.yukawa_wave_choice(l).is_none()));
    // A sparse level (CH4.0's term: m̂ below m*) is Rotation's within the crossover. A shape of
    // one pair has m̂ ≈ 1, below m* from p = 9 on every class (1.5 and more; at p ≤ 8 x86's m* is
    // below 1.1), so the check reads the candidates of degree 9 to the crossover.
    let sparse = build(HelmholtzM2l::Auto, 1e-6, Some(DEAR_WAVES)).with_level_shapes(Some(vec![
            LevelShape {
                pairs: 1,
                targets: 64
            };
            6
        ]));
    let within: Vec<usize> = (2..6)
        .filter(|&l| (9..=auto_yukawa_batched_max_degree(Isa::detect())).contains(&degrees[l]))
        .filter(|&l| sparse.yukawa_wave_choice(l).is_some())
        .collect();
    assert!(
        !within.is_empty(),
        "a candidate of degree 9 to the crossover"
    );
    for &l in &within {
        let c = sparse.yukawa_wave_choice(l).unwrap();
        assert_eq!(c.other, HelmholtzM2l::Rotation, "level {l}");
    }
    // Real k, real and complex charges: no choice of this model, and the same levels and degrees
    // under free and dear costs.
    let real_k = Wavenumber::new(20.0, 0.0).unwrap();
    for kind in [ChargeKind::Real, ChargeKind::Complex] {
        let real = |costs: YukawaM2lCosts| {
            let densities = Densities::new(real_k.kind(), kind, 1);
            HelmholtzOperator::<f64>::new(real_k, densities, &domain(), &degrees, false, 8)
                .unwrap()
                .with_plane_wave_tolerance(Some(1e-6))
                .with_yukawa_m2l_costs(Some(costs))
                .with_m2l(HelmholtzM2l::Auto, 0)
        };
        let (free, dear) = (real(FREE_WAVES), real(DEAR_WAVES));
        assert!(
            (0..6).all(|l| free.yukawa_wave_choice(l).is_none()),
            "{kind:?}"
        );
        assert_eq!(precisions(&free), precisions(&dear), "{kind:?}");
        assert_eq!(levels(&free), levels(&dear), "{kind:?}");
    }
}

/// Yukawa's waves by the degree rule's term (Helmholtz CH2.1d2b): with the term each level's
/// precision, resolving degree and raise form follow ε_l = ε min(1, e^{c₂ κ a}/max(1, c κ a₀)) at
/// the level's κ a = √3 κ̂₀ 2⁻ˡ and the domain's κ a₀ = √3 κ̂₀ (`DegreeRule::degree_for`'s
/// arguments), kept at min(ε, 10⁻⁸) or above, here by hand from `YukawaTerm::tolerance`; without
/// the term, near Laplace (c κ a₀ ≤ 1), for real and complex k and with named degrees the FMM's ε,
/// as before.
#[test]
fn yukawas_levels_by_the_terms_tolerance() {
    let term = CH2_3D2_YUKAWA;
    let degrees = [0, 0, 6, 8, 10, 12];
    let build = |k: Wavenumber, epsilon: Option<f64>, with_term: bool, raise: PlaneWaveRaise| {
        let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees, false, 8)
            .unwrap()
            .with_level_tolerances(epsilon.map(|e| {
                // The rule with the Yukawa term alone, as the builder hands its tolerances (CHA.7f).
                let rule = DegreeRule {
                    yukawa: Some(term),
                    complex: ComplexDegrees::RealPart,
                    ..DegreeRule::CALIBRATED
                };
                match with_term {
                    true => rule.level_tolerances(&k, &domain(), degrees.len(), e),
                    false => LevelTolerances::uniform(e, degrees.len()),
                }
            }))
            .with_plane_wave_raise(raise)
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
    };
    // ε_l^w by hand: r₀ = ½, so κ̂₀ = κ/2.
    let by_hand = |kappa: f64, l: usize, epsilon: f64| {
        let kappa_a0 = 3f64.sqrt() * kappa / 2.0;
        let kappa_a = kappa_a0 / f64::from(1u32 << l);
        term.tolerance(kappa_a, kappa_a0, epsilon)
            .max(epsilon.min(1e-8))
    };
    // κ = 30 (κ̂₀ = 15, c κ a₀ = 13): the term tightens every level, by 0.15 to 0.08.
    for epsilon in [1e-3, 1e-6, 1e-7, 1e-8] {
        let k = Wavenumber::new(0.0, 30.0).unwrap();
        let op = build(k, Some(epsilon), true, PlaneWaveRaise::Rule);
        let plain = build(k, Some(epsilon), false, PlaneWaveRaise::Rule);
        let level = build(k, Some(epsilon), true, PlaneWaveRaise::Level);
        assert_eq!(op.level_tolerances().map(|t| t.epsilon()), Some(epsilon));
        for (l, &p_l) in degrees.iter().enumerate().skip(2) {
            let tolerance = by_hand(30.0, l, epsilon);
            assert!(
                tolerance < epsilon || epsilon <= 1e-8,
                "ε {epsilon}, level {l}"
            );
            assert_eq!(
                op.plane_wave_tolerance(l),
                Some(tolerance),
                "ε {epsilon}, l {l}"
            );
            assert_eq!(plain.plane_wave_tolerance(l), Some(epsilon));
            let want = precision_for_tolerance(tolerance);
            assert_eq!(op.plane_wave_precision(l), want, "ε {epsilon}, level {l}");
            assert_eq!(
                plain.plane_wave_precision(l),
                precision_for_tolerance(epsilon)
            );
            let p_w = plane_wave_degree(p_l, tolerance);
            assert_eq!(op.degree(l), p_w, "ε {epsilon}, level {l}");
            assert_eq!(
                plain.degree(l),
                plane_wave_degree(p_l, epsilon),
                "ε {epsilon}, level {l}"
            );
            // The rule's raise form at the level's tolerance: the translations at p_l under
            // `M2l` (10⁻⁷ ≤ ε_l < 10⁻⁶) and `Leaves` (below); `Level` names them at p_w.
            assert_eq!(op.translation_degree(l), p_l, "ε {epsilon}, l {l}");
            assert_eq!(level.translation_degree(l), p_w, "ε {epsilon}, level {l}");
        }
        // At 10⁻³ the term's ε_l ≥ 10⁻⁶ keeps iprec 2 at p_l; at 10⁻⁶ it takes iprec 3, raised.
        if epsilon == 1e-3 {
            assert_eq!(op.plane_wave_precision(2), Some(Iprec2));
            assert_eq!(plain.plane_wave_precision(2), Some(Iprec2));
            assert_eq!(op.plane_wave_precision(5), Some(Iprec2));
            assert_eq!(op.degree(5), degrees[5]);
        }
        if epsilon == 1e-6 {
            assert_eq!(op.plane_wave_precision(2), Some(Iprec3));
            assert_eq!(plain.plane_wave_precision(2), Some(Iprec2));
            assert_eq!(op.degree(2), 28);
            assert_eq!(op.degree(4), 32);
            assert_eq!(plain.degree(2), degrees[2]);
        }
        // At 10⁻⁸ the clamp keeps every level at 10⁻⁸: the plain rule's levels and degrees.
        if epsilon == 1e-8 {
            for l in 0..degrees.len() {
                assert_eq!(op.plane_wave_precision(l), plain.plane_wave_precision(l));
                assert_eq!(op.degree(l), plain.degree(l));
            }
        }
    }
    // Below 10⁻⁸ no level has waves, with the term or without.
    let below = build(
        Wavenumber::new(0.0, 30.0).unwrap(),
        Some(1e-9),
        true,
        PlaneWaveRaise::Rule,
    );
    assert!((0..degrees.len()).all(|l| below.plane_wave_precision(l).is_none()));
    // Near Laplace (κ = 0.5, c κ a₀ = 0.22 ≤ 1) ε_l = ε: the plain rule's levels and degrees.
    // Real and complex k and named degrees (no tolerance) read ε, or none, whatever the term.
    for (k, epsilon) in [
        (Wavenumber::new(0.0, 0.5).unwrap(), Some(1e-6)),
        (Wavenumber::new(20.0, 0.0).unwrap(), Some(1e-6)),
        (Wavenumber::new(20.0, 2.0).unwrap(), Some(1e-7)),
        (Wavenumber::new(0.0, 30.0).unwrap(), None),
    ] {
        let (op, plain) = (
            build(k, epsilon, true, PlaneWaveRaise::Rule),
            build(k, epsilon, false, PlaneWaveRaise::Rule),
        );
        for l in 0..degrees.len() {
            assert_eq!(op.plane_wave_tolerance(l), epsilon, "{k:?}, level {l}");
            assert_eq!(op.plane_wave_precision(l), plain.plane_wave_precision(l));
            assert_eq!(op.degree(l), plain.degree(l), "{k:?}, level {l}");
            assert_eq!(op.translation_degree(l), plain.translation_degree(l));
        }
        assert_eq!(op.plane_wave_bytes(), plain.plane_wave_bytes(), "{k:?}");
    }
}

/// Complex k's waves by the degree rule's complex-k term (Helmholtz CH5.1b), as Yukawa's by its
/// term: with the term each level's precision, resolving degree and raise form follow ε_l = ε
/// min(1, e^{c₂ Im(k) a}/min(F, max(1, c Im(k) a₀))) at the level's Im(k) a = √3 Im k̂₀ 2⁻ˡ and the
/// domain's Im(k) a₀ = √3 Im k̂₀, kept at min(ε, 10⁻⁸) or above, here by hand from
/// `ComplexTerm::tolerance`; without the term, and for real k and Yukawa with it, the FMM's ε.
#[test]
fn complex_levels_by_the_complex_terms_tolerance() {
    let term = ComplexTerm {
        scale: 12.0,
        damping: 0.1,
        cap: 100.0,
        norm: None,
    };
    let degrees = [0, 0, 16, 12, 10, 10];
    let build = |k: Wavenumber, epsilon: Option<f64>, with_term: bool| {
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees, false, 8)
            .unwrap()
            .with_level_tolerances(epsilon.map(|e| match with_term {
                true => scaled(term).level_tolerances(&k, &domain(), degrees.len(), e),
                false => LevelTolerances::uniform(e, degrees.len()),
            }))
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
    };
    // r₀ = ½, so Im k̂₀ = Im k / 2: k = 20 + 10i gives Im(k) a₀ = 8.66, the scale capped at 100.
    let by_hand = |im: f64, l: usize, epsilon: f64| {
        let im_a0 = 3f64.sqrt() * im / 2.0;
        let im_a = im_a0 / f64::from(1u32 << l);
        term.tolerance(im_a, im_a0, 0.0, epsilon)
            .max(epsilon.min(1e-8))
    };
    let k = Wavenumber::new(20.0, 10.0).unwrap();
    for epsilon in [1e-3, 1e-6, 1e-8] {
        let (op, plain) = (
            build(k, Some(epsilon), true),
            build(k, Some(epsilon), false),
        );
        assert_ne!(op.level_tolerances(), plain.level_tolerances());
        for (l, &p_l) in degrees.iter().enumerate().skip(2) {
            let tolerance = by_hand(10.0, l, epsilon);
            assert!(tolerance < epsilon || epsilon <= 1e-8, "ε {epsilon}, l {l}");
            assert_eq!(
                op.plane_wave_tolerance(l),
                Some(tolerance),
                "ε {epsilon}, l {l}"
            );
            assert_eq!(plain.plane_wave_tolerance(l), Some(epsilon));
            assert_eq!(
                op.plane_wave_precision(l),
                precision_for_tolerance(tolerance),
                "ε {epsilon}, l {l}"
            );
            if op.plane_wave_precision(l).is_some() {
                assert_eq!(
                    op.degree(l),
                    plane_wave_degree(p_l, tolerance),
                    "ε {epsilon}, l {l}"
                );
            }
        }
    }
    // Real k and Yukawa (without a Yukawa term) read ε whatever the complex-k term.
    for k in [
        Wavenumber::new(20.0, 0.0).unwrap(),
        Wavenumber::new(0.0, 30.0).unwrap(),
    ] {
        let (op, plain) = (build(k, Some(1e-6), true), build(k, Some(1e-6), false));
        for l in 0..degrees.len() {
            assert_eq!(op.plane_wave_tolerance(l), Some(1e-6), "{k:?}, level {l}");
            assert_eq!(op.plane_wave_precision(l), plain.plane_wave_precision(l));
            assert_eq!(op.degree(l), plain.degree(l), "{k:?}, level {l}");
        }
    }
}

/// Complex k's waves under a term with the field-norm part (Helmholtz CH5.4a): each level's tolerance
/// the term's ε_l at the level's Im(k) a, the domain's Im(k) a₀ and |k| a₀ = √3 |k̂₀|, kept at
/// min(ε, 10⁻⁸) or above. k = 200 + 4i on r₀ = ½: Im(k) a₀ = 3.46, the ramp 41.6, the field norm
/// min(e^{4}, 100.01) = 54.6, so the norm binds and the levels are tighter than under the ramp alone.
#[test]
fn complex_levels_by_the_field_norm() {
    let ramp = ComplexTerm {
        scale: 12.0,
        damping: 0.1,
        cap: 100.0,
        norm: None,
    };
    let term = ComplexTerm {
        norm: Some(FieldNorm::MODEL),
        ..ramp
    };
    let degrees = [0, 0, 16, 12, 10, 10];
    let k = Wavenumber::new(200.0, 4.0).unwrap();
    let build = |term: ComplexTerm, epsilon: f64| {
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees, false, 8)
            .unwrap()
            .with_level_tolerances(Some(scaled(term).level_tolerances(
                &k,
                &domain(),
                degrees.len(),
                epsilon,
            )))
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
    };
    let im_a0 = 3f64.sqrt() * 4.0 / 2.0;
    let abs_a0 = 3f64.sqrt() * 200f64.hypot(4.0) / 2.0;
    for epsilon in [1e-3, 1e-5, 1e-8] {
        let (op, plain) = (build(term, epsilon), build(ramp, epsilon));
        for l in 2..degrees.len() {
            let im_a = im_a0 / f64::from(1u32 << l);
            let floor = epsilon.min(1e-8);
            let tolerance = term.tolerance(im_a, im_a0, abs_a0, epsilon).max(floor);
            assert_eq!(
                op.plane_wave_tolerance(l),
                Some(tolerance),
                "ε {epsilon}, l {l}"
            );
            let by_ramp = ramp.tolerance(im_a, im_a0, abs_a0, epsilon).max(floor);
            assert_eq!(plain.plane_wave_tolerance(l), Some(by_ramp));
            assert!(tolerance < by_ramp || epsilon <= 1e-8, "ε {epsilon}, l {l}");
        }
    }
}

/// The waves buffer (CH6.2a): sized from the plan's boxes per level and the bound, at least
/// `MIN_BUFFER_BOXES` boxes of a level (or the level's boxes), at most every box of it, in
/// either order of the calls; counted in `plane_wave_bytes`; nothing under Rotation.
#[test]
fn the_waves_buffer_is_bounded() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let boxes = [1, 8, 64, 512, 4096, 32768];
    let op = || {
        operator(k, ChargeKind::Complex, 1, PlaneWavePrecision::Rule).with_plane_wave_boxes(&boxes)
    };
    // The reals of one box's up and down waves on each level with waves (levels 2–4).
    let precisions = select(Complex::new(10.0, 0.0), &DEGREES, None);
    let m2l = PlaneWaveM2l::<f64>::build(
        Complex::new(10.0, 0.0),
        &DEGREES,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        None,
    );
    let box_waves: Vec<Option<usize>> = (0..DEGREES.len())
        .map(|l| m2l.level(l).map(|level| 2 * level.tables().wave_len()))
        .collect();
    // Each level's boxes in the buffer at a bound: as many as fit, at least the floor, at
    // most the level's; the buffer and the source list the largest of them, the positions
    // the largest level's boxes, the rest (tables and scratch) the same at every bound.
    let capacity = |bound: Option<usize>, l: usize| {
        let w = box_waves[l].map_or(0, |w| w * size_of::<f64>());
        bound
            .map_or(boxes[l], |b| (b / w).max(MIN_BUFFER_BOXES))
            .min(boxes[l])
    };
    let largest = |f: &dyn Fn(usize) -> usize| {
        (0..DEGREES.len())
            .filter(|&l| box_waves[l].is_some())
            .map(f)
            .max()
            .unwrap()
    };
    let buffer =
        |bound| largest(&|l| capacity(bound, l) * box_waves[l].unwrap() * size_of::<f64>());
    let held =
        |bound| buffer(bound) + 4 * (largest(&|l| capacity(bound, l)) + largest(&|l| boxes[l]));
    let whole = buffer(None);
    let floor = largest(&|l| boxes[l].min(MIN_BUFFER_BOXES) * box_waves[l].unwrap() * 8);

    let unbounded = op();
    let rest = unbounded.plane_wave_bytes() - held(None);
    assert_eq!(unbounded.plane_wave_buffer(), None);
    assert_eq!(unbounded.plane_wave_buffer_bytes(), whole);
    assert!(rest >= m2l.bytes());
    assert_eq!(unbounded.plane_wave_counts(), PlaneWaveCounts::default());
    for bound in [
        0,
        1,
        floor / 2,
        floor,
        whole / 5,
        whole / 2,
        whole,
        usize::MAX,
    ] {
        let op = op().with_plane_wave_buffer(Some(bound));
        assert_eq!(op.plane_wave_buffer(), Some(bound));
        assert_eq!(
            op.plane_wave_buffer_bytes(),
            buffer(Some(bound)),
            "bound {bound}"
        );
        assert_eq!(
            op.plane_wave_bytes(),
            rest + held(Some(bound)),
            "bound {bound}"
        );
        assert!(op.plane_wave_buffer_bytes() >= floor);
        assert!(op.plane_wave_buffer_bytes() <= bound.max(floor).min(whole));
    }
    // One active level. At the exact cutoff a second column fits,
    // while one byte less leaves the original single-column buffer.
    let mut single_level = [0; 6];
    single_level[2] = 512;
    let bytes = single_level[2] * box_waves[2].unwrap() * size_of::<f64>();
    for (limit, expected) in [(2 * bytes - 1, bytes), (2 * bytes, 2 * bytes)] {
        let paired = operator(k, ChargeKind::Complex, 3, PlaneWavePrecision::Rule)
            .with_plane_wave_buffer(Some(limit))
            .with_plane_wave_boxes(&single_level);
        assert_eq!(paired.plane_wave_buffer_bytes(), expected);
    }
    let middle = whole / 5;
    let op = op().with_plane_wave_buffer(Some(middle));
    // The order of the calls does not matter.
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let before = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_plane_wave_buffer(Some(middle))
        .with_plane_wave_boxes(&boxes)
        .with_m2l(HelmholtzM2l::PlaneWave, 0);
    assert_eq!(
        before.plane_wave_buffer_bytes(),
        op.plane_wave_buffer_bytes()
    );
    assert_eq!(before.plane_wave_bytes(), op.plane_wave_bytes());
    // Rotation holds none of it.
    let rotation = op.with_m2l(HelmholtzM2l::Rotation, 0);
    assert_eq!(rotation.plane_wave_buffer_bytes(), 0);
    assert_eq!(rotation.plane_wave_bytes(), 0);
}

/// The waves only on the levels with V pairs (Helmholtz CH8.5): a level with waves whose count
/// of V sources is 0 (`with_diagonal_sources`, the builder's agreed counts) takes no waves
/// tables, buffer or scratch, under PlaneWave and under Auto at the raised degrees of 10⁻⁸;
/// it keeps its choice: the degrees, the RCR tables, the M2L, its precision and waves, and the
/// work per level, before and after the tables, are the operator's without the counts; with
/// every level's count 0 nothing of the waves is held; the test hook builds them back.
#[test]
fn the_waves_only_where_v_pairs() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let boxes = [1, 8, 64, 512, 4096, 32768];
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let plane_wave = || {
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
            .unwrap()
            .with_plane_wave_tolerance(Some(1e-8))
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
            .with_plane_wave_boxes(&boxes)
    };
    let auto = || {
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
            .unwrap()
            .with_plane_wave_tolerance(Some(1e-8))
            .with_m2l_plane_wave_min_degree(Some(0))
            .with_m2l(HelmholtzM2l::Auto, usize::MAX)
            .with_plane_wave_boxes(&boxes)
    };
    let built = |op: &HelmholtzOperator<f64>, l: usize| {
        op.plane_wave_table_build()
            .levels
            .get(l)
            .is_some_and(|b| b.bytes > 0)
    };
    // What the levels report and cost, which the counts leave as they are.
    let report = |op: &HelmholtzOperator<f64>| {
        let levels: Vec<_> = (0..op.nlevels())
            .map(|l| {
                (
                    op.m2l_on(l),
                    op.plane_wave_precision(l),
                    op.plane_wave_waves(l),
                    op.degree(l),
                    op.translation_degree(l),
                    op.tables().m2l_degree(l),
                    op.tables().has_m2l(l),
                    op.diagonal_classes(l),
                )
            })
            .collect();
        (levels, op.level_work(false), op.planned_level_work(false))
    };
    for (what, make) in [
        (
            "PlaneWave",
            &plane_wave as &dyn Fn() -> HelmholtzOperator<f64>,
        ),
        ("Auto", &auto),
    ] {
        let full = make();
        let finest = DEGREES.len() - 1;
        assert!(
            (2..=finest).all(|l| built(&full, l)),
            "{what}: waves on levels 2–5"
        );
        // The finest level without V pairs: no tables there, the buffer for the others.
        let mut counts = vec![1; DEGREES.len()];
        counts[finest] = 0;
        let left = make().with_diagonal_sources(Some(counts));
        assert_eq!(report(&left), report(&full), "{what}");
        assert_eq!(precisions(&left), precisions(&full), "{what}");
        assert_eq!(left.m2l_on(finest), HelmholtzM2l::PlaneWave, "{what}");
        assert!(!built(&left, finest), "{what}: tables on the finest level");
        // The other levels' builds (parts and bytes; their seconds are clock reads).
        let parts = |op: &HelmholtzOperator<f64>, l: usize| {
            let b = &op.plane_wave_table_build().levels[l];
            (b.built, b.reused, b.bytes)
        };
        for l in 0..finest {
            assert_eq!(parts(&left, l), parts(&full, l), "{what}: level {l}");
        }
        let box_bytes = |l: usize| 2 * left.plane_wave_waves(l) * 2 * size_of::<f64>();
        let buffer = |levels: core::ops::Range<usize>| {
            levels.map(|l| boxes[l] * box_bytes(l)).max().unwrap()
        };
        assert_eq!(left.plane_wave_buffer_bytes(), buffer(2..finest), "{what}");
        assert_eq!(
            full.plane_wave_buffer_bytes(),
            buffer(2..finest + 1),
            "{what}"
        );
        assert!(
            left.plane_wave_bytes() < full.plane_wave_bytes(),
            "{what}: {} against {} bytes",
            left.plane_wave_bytes(),
            full.plane_wave_bytes()
        );
        // No level with V pairs: nothing of the waves held, the choice the same.
        let none = make().with_diagonal_sources(Some(vec![0; DEGREES.len()]));
        assert_eq!(report(&none), report(&full), "{what}");
        assert_eq!(none.plane_wave_bytes(), 0, "{what}");
        assert_eq!(none.plane_wave_buffer_bytes(), 0, "{what}");
        // The test hook: the tables before CH8.5.
        let hook = none.with_m2l_tables_everywhere(true);
        assert!((2..=finest).all(|l| built(&hook, l)), "{what}: the hook");
        assert_eq!(hook.plane_wave_bytes(), full.plane_wave_bytes(), "{what}");
        assert_eq!(precisions(&hook), precisions(&full), "{what}");
    }
}

#[test]
fn the_rule_reads_the_tolerance() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    for (tolerance, want) in [
        (1e-3, Some(Iprec2)),
        (1e-6, Some(Iprec2)),
        (1e-7, Some(Iprec3)),
        (1e-9, None),
    ] {
        let mut expected = vec![want; 6];
        expected[..2].fill(None);
        // Before and after `with_m2l`, the same.
        let op = operator(k, ChargeKind::Complex, 1, PlaneWavePrecision::Rule)
            .with_plane_wave_tolerance(Some(tolerance));
        assert_eq!(precisions(&op), expected, "ε = {tolerance:e}");
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let before = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
            .unwrap()
            .with_plane_wave_tolerance(Some(tolerance))
            .with_m2l(HelmholtzM2l::PlaneWave, 0);
        assert_eq!(precisions(&before), expected);
        assert_eq!(
            expected,
            select(Complex::new(10.0, 0.0), &DEGREES, Some(tolerance))
        );
        // Named precisions ignore it.
        let named = op.with_plane_wave_precision(PlaneWavePrecision::PerLevel(vec![
            None,
            None,
            Some(Iprec1),
        ]));
        assert_eq!(
            precisions(&named),
            [None, None, Some(Iprec1), None, None, None]
        );
    }
    // Back to no tolerance: the degrees.
    let op = operator(k, ChargeKind::Complex, 1, PlaneWavePrecision::Rule)
        .with_plane_wave_tolerance(Some(1e-8))
        .with_plane_wave_tolerance(None);
    assert_eq!(precisions(&op)[4], Some(Iprec2));
    assert_eq!(
        precisions(&op),
        select(Complex::new(10.0, 0.0), &DEGREES, None)
    );
}

/// The degrees an operator runs at, level by level.
fn degrees(op: &HelmholtzOperator<f64>) -> Vec<usize> {
    (0..op.nlevels()).map(|l| op.degree(l)).collect()
}

/// Below 10⁻⁶ the rule raises every level with a quadrature to the resolving degree
/// (Helmholtz CH6.1g; CH6.1f's candidate 4), the store sizes and the operators of the level
/// with it (its translations to and from the parent by `PlaneWaveRaise`, CH6.1h); a later setting without those waves takes the degrees given back. Named
/// precisions and named degrees raise nothing; Auto takes the raised levels at 10⁻⁷ and 10⁻⁸
/// (D8's bound lifted in 10⁻⁷ ≤ ε < 10⁻⁶ by CH6.1h's sign-off).
#[test]
fn the_rule_raises_the_degrees_below_the_level_degrees_tolerance() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let given =
        || HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8).unwrap();
    let sizes = |op: &HelmholtzOperator<f64>| -> Vec<(usize, usize)> {
        (0..op.nlevels())
            .map(|l| (op.multipole_size(l), op.local_size(l)))
            .collect()
    };
    let given_sizes = sizes(&given());
    for (tolerance, precision, d) in [(1e-6, Iprec2, 0), (1e-7, Iprec3, 28), (1e-8, Iprec3, 32)] {
        let raised: Vec<usize> = DEGREES
            .iter()
            .enumerate()
            .map(|(l, &p)| if l >= 2 { p.max(d) } else { p })
            .collect();
        let op = given()
            .with_plane_wave_tolerance(Some(tolerance))
            .with_m2l(HelmholtzM2l::PlaneWave, 0);
        let mut want = vec![Some(precision); DEGREES.len()];
        want[..2].fill(None);
        assert_eq!(precisions(&op), want, "ε = {tolerance:e}");
        assert_eq!(degrees(&op), raised, "ε = {tolerance:e}");
        let base: Vec<usize> = (0..op.nlevels()).map(|l| op.base_degree(l)).collect();
        assert_eq!(base, DEGREES);
        // The stores and the tables of the raised degrees: an operator named at them.
        let named =
            HelmholtzOperator::<f64>::new(k, densities, &domain(), &raised, false, 8).unwrap();
        assert_eq!(sizes(&op), sizes(&named), "ε = {tolerance:e}");
        // The expansions' degrees; the translations' by the default form (CH6.1h).
        for (l, &p) in raised.iter().enumerate() {
            assert_eq!(op.tables().m2l_degree(l), p, "level {l}");
            assert_eq!(op.tables().degree(l), DEGREES[l], "level {l}");
        }
        // The order of the calls does not matter.
        let after = given()
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
            .with_plane_wave_tolerance(Some(tolerance));
        assert_eq!(degrees(&after), raised);
        assert_eq!(precisions(&after), want);
        // Rotation afterwards: the degrees given, and their stores.
        let rotation = op.with_m2l(HelmholtzM2l::Rotation, 0);
        assert_eq!(degrees(&rotation), DEGREES);
        assert_eq!(sizes(&rotation), given_sizes);
        // Named precisions raise nothing.
        let named = rotation
            .with_m2l(HelmholtzM2l::PlaneWave, 0)
            .with_plane_wave_precision(PlaneWavePrecision::PerLevel(vec![Some(precision); 6]));
        assert_eq!(degrees(&named), DEGREES);
        assert_eq!(precisions(&named), want);
        // Auto (f64, the exponential M2L from degree 0) takes the rule's levels, raised, at
        // every tolerance (D8's bound lifted at 10⁻⁷ ≤ ε < 10⁻⁶, CH6.1h's sign-off,
        // 2026-11-11).
        let auto = given()
            .with_plane_wave_tolerance(Some(tolerance))
            .with_m2l_plane_wave_min_degree(Some(0))
            .with_m2l(HelmholtzM2l::Auto, 0);
        assert_eq!(degrees(&auto), raised, "Auto at ε = {tolerance:e}");
        assert_eq!(precisions(&auto), want, "Auto at ε = {tolerance:e}");
    }
    // Without a tolerance (named degrees) nothing is raised.
    let op = given().with_m2l(HelmholtzM2l::PlaneWave, 0);
    assert_eq!(degrees(&op), DEGREES);
    // And below the rule's tolerances no level has waves, none raised.
    let op = given()
        .with_plane_wave_tolerance(Some(1e-9))
        .with_m2l(HelmholtzM2l::PlaneWave, 0);
    assert_eq!(degrees(&op), DEGREES);
    assert_eq!(precisions(&op), vec![None; 6]);
}

/// The translation degrees an operator runs at, level by level.
fn translation_degrees(op: &HelmholtzOperator<f64>) -> Vec<usize> {
    (0..op.nlevels())
        .map(|l| op.translation_degree(l))
        .collect()
}

/// [`PlaneWaveRaise::Leaves`] and [`PlaneWaveRaise::M2l`] (Helmholtz CH6.1h): the raised
/// levels' stores, M2L and tables at the resolving degree as under [`PlaneWaveRaise::Level`],
/// their translations to and from the parent at the degrees given; the M2L pair body the
/// same bits under every form; the leaves' P2M and L2P `Level`'s under `Leaves` and, under
/// `M2l`, Rotation's at the degrees given on the first degrees, the multipole's others zero;
/// the default, [`PlaneWaveRaise::Rule`], `M2l`'s at 10⁻⁷ and `Leaves`' at 10⁻⁸ (signed off
/// 2026-11-11); the setting kept in either order of the calls, Rotation afterwards back at
/// the degrees given, Auto alike, and nothing raised at 10⁻⁶.
#[test]
fn the_raised_levels_translations_keep_the_degrees_given() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let given =
        || HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8).unwrap();
    let sizes = |op: &HelmholtzOperator<f64>| -> Vec<(usize, usize)> {
        (0..op.nlevels())
            .map(|l| (op.multipole_size(l), op.local_size(l)))
            .collect()
    };
    assert_eq!(given().plane_wave_raise(), PlaneWaveRaise::Rule);
    assert_eq!(PlaneWaveRaise::default(), PlaneWaveRaise::Rule);
    for (tolerance, want) in [
        (Some(1e-6), PlaneWaveRaise::M2l),
        (Some(1e-7), PlaneWaveRaise::M2l),
        (Some(9.9e-8), PlaneWaveRaise::Leaves),
        (Some(1e-8), PlaneWaveRaise::Leaves),
        (None, PlaneWaveRaise::M2l),
    ] {
        assert_eq!(
            PlaneWaveRaise::Rule.resolved(tolerance),
            want,
            "{tolerance:?}"
        );
        assert_eq!(
            PlaneWaveRaise::Level.resolved(tolerance),
            PlaneWaveRaise::Level
        );
    }
    let mut rotation = given().with_m2l(HelmholtzM2l::Rotation, 0);
    // A leaf of level 4 (degree 15 given) with 8 sources and targets in its units.
    let leaf = morton::from_index_and_level([3, 5, 6], 4);
    let mut rng = SplitMix64::new(5);
    let n = 8;
    let mut chunk: Vec<f64> = (0..3 * n).map(|_| 0.9 * rng.signed()).collect();
    let charges: Vec<[f64; 2]> = (0..n).map(|_| [rng.signed(), rng.signed()]).collect();
    for (j, &[re, im]) in charges.iter().enumerate() {
        chunk.extend([re, im]);
        assert_eq!(densities.charge_index(n, j, 0, 1), 3 * n + 2 * j + 1);
    }
    let targets: Vec<f64> = (0..3 * n).map(|_| 0.9 * rng.signed()).collect();
    for (tolerance, d) in [(1e-6, 0), (1e-7, 28), (1e-8, 32)] {
        let raised: Vec<usize> = DEGREES
            .iter()
            .enumerate()
            .map(|(l, &p)| if l >= 2 { p.max(d) } else { p })
            .collect();
        let plane_wave = |raise| {
            given()
                .with_plane_wave_tolerance(Some(tolerance))
                .with_plane_wave_raise(raise)
                .with_m2l(HelmholtzM2l::PlaneWave, 0)
        };
        let mut level = plane_wave(PlaneWaveRaise::Level);
        assert_eq!(degrees(&level), raised, "ε = {tolerance:e}");
        assert_eq!(translation_degrees(&level), raised, "ε = {tolerance:e}");
        // The default, the rule's form: the translations at the degrees given.
        let mut default = given()
            .with_plane_wave_tolerance(Some(tolerance))
            .with_m2l(HelmholtzM2l::PlaneWave, 0);
        assert_eq!(degrees(&default), raised);
        assert_eq!(translation_degrees(&default), DEGREES);
        let rule = PlaneWaveRaise::Rule.resolved(Some(tolerance));
        let multipole_size = level.multipole_size(4);
        let local: Vec<f64> = (0..level.local_size(4)).map(|_| rng.signed()).collect();
        let mut level_multipole = vec![0.0; multipole_size];
        level.p2m(leaf, &chunk, &mut level_multipole);
        let mut level_output = vec![0.0; level.target_output_point_size() * n];
        level.l2p(leaf, &local, &targets, &mut level_output);
        let mut default_multipole = vec![0.0; multipole_size];
        default.p2m(leaf, &chunk, &mut default_multipole);
        let mut default_output = vec![0.0; level_output.len()];
        default.l2p(leaf, &local, &targets, &mut default_output);
        for raise in [PlaneWaveRaise::Leaves, PlaneWaveRaise::M2l] {
            let what = format!("{raise:?} at ε = {tolerance:e}");
            let mut op = plane_wave(raise);
            assert_eq!(op.plane_wave_raise(), raise);
            assert_eq!(degrees(&op), raised, "{what}");
            assert_eq!(translation_degrees(&op), DEGREES, "{what}");
            assert_eq!(sizes(&op), sizes(&level), "{what}");
            assert_eq!(precisions(&op), precisions(&level), "{what}");
            for (l, (&p, &q)) in DEGREES.iter().zip(&raised).enumerate() {
                assert_eq!(op.tables().degree(l), p, "{what}, level {l}");
                assert_eq!(op.tables().m2l_degree(l), q, "{what}, level {l}");
            }
            // The M2L of a raised level reads and fills whole expansions at p_w: the same
            // bits.
            for level_index in 2..DEGREES.len() {
                let multipole: Vec<f64> = (0..op.multipole_size(level_index))
                    .map(|_| rng.signed())
                    .collect();
                let start: Vec<f64> = (0..op.local_size(level_index))
                    .map(|_| rng.signed())
                    .collect();
                let (source, target) = pair(level_index, 100);
                let (mut a, mut b) = (start.clone(), start);
                level.m2l(source, target, 100, &multipole, &mut a);
                op.m2l(source, target, 100, &multipole, &mut b);
                assert!(a == b, "{what}, level {level_index}: M2L");
            }
            // The leaf's P2M and L2P: `Level`'s, or under `M2l` Rotation's at the degree
            // given on the first degrees.
            let mut multipole = vec![0.0; multipole_size];
            op.p2m(leaf, &chunk, &mut multipole);
            let mut output = vec![0.0; level_output.len()];
            op.l2p(leaf, &local, &targets, &mut output);
            if raise == rule {
                assert!(multipole == default_multipole, "{what}: the default's P2M");
                assert!(output == default_output, "{what}: the default's L2P");
            }
            let (q, p) = (raised[4], DEGREES[4]);
            if raise == PlaneWaveRaise::Leaves || q == p {
                assert!(multipole == level_multipole, "{what}: P2M");
                assert!(output == level_output, "{what}: L2P");
            } else {
                let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
                let mut want = vec![0.0; rotation.multipole_size(4)];
                rotation.p2m(leaf, &chunk, &mut want);
                for (plane, want) in want.chunks_exact(len).enumerate() {
                    let got = &multipole[plane * stride..(plane + 1) * stride];
                    assert!(got[..len] == *want, "{what}: P2M's first degrees");
                    assert!(got[len..].iter().all(|&x| x == 0.0), "{what}: P2M above p");
                }
                let first: Vec<f64> = local
                    .chunks_exact(stride)
                    .flat_map(|plane| plane[..len].iter().copied())
                    .collect();
                let mut want = vec![0.0; output.len()];
                rotation.l2p(leaf, &first, &targets, &mut want);
                assert!(output == want, "{what}: L2P on the first degrees");
            }
            // Named first, then the M2L chosen: the same; Rotation afterwards: the degrees
            // given.
            let after = given()
                .with_m2l(HelmholtzM2l::PlaneWave, 0)
                .with_plane_wave_tolerance(Some(tolerance))
                .with_plane_wave_raise(raise);
            assert_eq!(degrees(&after), raised, "{what}");
            assert_eq!(translation_degrees(&after), DEGREES, "{what}");
            let back = op.with_m2l(HelmholtzM2l::Rotation, 0);
            assert_eq!(degrees(&back), DEGREES, "{what}");
            assert_eq!(translation_degrees(&back), DEGREES, "{what}");
            assert_eq!(back.plane_wave_raise(), raise, "{what}");
            // Auto raises the same levels with the translations kept.
            let auto = given()
                .with_plane_wave_tolerance(Some(tolerance))
                .with_plane_wave_raise(raise)
                .with_m2l_plane_wave_min_degree(Some(0))
                .with_m2l(HelmholtzM2l::Auto, 0);
            assert_eq!(degrees(&auto), raised, "Auto, {what}");
            assert_eq!(translation_degrees(&auto), DEGREES, "Auto, {what}");
        }
    }
}

/// The leaf operators of a raised level (Helmholtz CH6.1h), at ε = 10⁻⁸ on level 4 (15 → 32),
/// with one multipole plane (real k, real charges) and two (complex k, complex charges): under
/// [`PlaneWaveRaise::Leaves`] P2M, L2P, P2L and M2P are `Level`'s bit for bit; under
/// [`PlaneWaveRaise::M2l`] Rotation's at the degree given on the first degrees, P2M's and
/// P2L's others zero.
#[test]
fn the_raised_levels_leaf_operators_by_the_form() {
    // The target leaf on level 4, a W box on level 5 (a child of a neighbour, not adjacent),
    // an X leaf on level 3 (a neighbour of the parent, not adjacent).
    let leaf = morton::from_index_and_level([3, 5, 6], 4);
    let w_box = morton::from_index_and_level([9, 10, 12], 5);
    let x_leaf = morton::from_index_and_level([0, 2, 3], 3);
    for (k, kind) in [
        (Wavenumber::new(20.0, 0.0).unwrap(), ChargeKind::Real),
        (Wavenumber::new(20.0, 2.0).unwrap(), ChargeKind::Complex),
    ] {
        let densities = Densities::new(k.kind(), kind, 1);
        let planes = densities.multipole_planes();
        let op = |m2l, raise| {
            HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
                .unwrap()
                .with_plane_wave_tolerance(Some(1e-8))
                .with_plane_wave_raise(raise)
                .with_m2l(m2l, 0)
        };
        let mut rotation = op(HelmholtzM2l::Rotation, PlaneWaveRaise::Level);
        let mut level = op(HelmholtzM2l::PlaneWave, PlaneWaveRaise::Level);
        let mut leaves = op(HelmholtzM2l::PlaneWave, PlaneWaveRaise::Leaves);
        let mut m2l = op(HelmholtzM2l::PlaneWave, PlaneWaveRaise::M2l);
        assert_eq!((level.degree(4), level.degree(5)), (32, 32), "{kind:?}");
        assert_eq!(m2l.translation_degree(4), 15, "{kind:?}");
        // 8 sources and targets in the leaf's units; the charges after the positions.
        let mut rng = SplitMix64::new(9);
        let n = 8;
        let columns = densities.source_point_size() - 3;
        let chunk: Vec<f64> = (0..(3 + columns) * n)
            .map(|i| {
                if i < 3 * n {
                    0.9 * rng.signed()
                } else {
                    rng.signed()
                }
            })
            .collect();
        let targets: Vec<f64> = (0..3 * n).map(|_| 0.9 * rng.signed()).collect();
        let output_len = level.target_output_point_size() * n;
        type Ops<'a> = [&'a mut HelmholtzOperator<f64>; 3];
        let what = |name: &str| format!("{kind:?}: {name}");
        // P2M into the leaf, P2L from the X leaf into the leaf as a box.
        for (name, source) in [("P2M", None), ("P2L", Some(x_leaf))] {
            let run = |op: &mut HelmholtzOperator<f64>| {
                let size = match source {
                    None => op.multipole_size(4),
                    Some(_) => op.local_size(4),
                };
                let mut out = vec![0.0; size];
                match source {
                    None => op.p2m(leaf, &chunk, &mut out),
                    Some(s) => op.p2l(s, leaf, &chunk, &mut out),
                }
                out
            };
            let [a, b, c]: Ops = [&mut level, &mut leaves, &mut m2l];
            let (at_level, at_leaves, at_m2l) = (run(a), run(b), run(c));
            assert!(at_leaves == at_level, "{}", what(name));
            let want = run(&mut rotation);
            let plane_count = if source.is_some() { 2 } else { planes };
            check_first_degrees(&at_m2l, &want, plane_count, 15, 32, &what(name));
        }
        // L2P from the leaf's local, M2P from the W box's multipole.
        let local: Vec<f64> = (0..level.local_size(4)).map(|_| rng.signed()).collect();
        let multipole: Vec<f64> = (0..level.multipole_size(5)).map(|_| rng.signed()).collect();
        for (name, from, plane_count, p) in
            [("L2P", &local, 2, 15), ("M2P", &multipole, planes, 22)]
        {
            let run = |op: &mut HelmholtzOperator<f64>, input: &[f64]| {
                let mut out = vec![0.0; output_len];
                match name {
                    "L2P" => op.l2p(leaf, input, &targets, &mut out),
                    _ => op.m2p(w_box, leaf, input, &targets, &mut out),
                }
                out
            };
            let at_level = run(&mut level, from);
            assert!(run(&mut leaves, from) == at_level, "{}", what(name));
            let first = first_degrees(from, plane_count, p, 32);
            assert!(
                run(&mut m2l, from) == run(&mut rotation, &first),
                "{}: Rotation's on the first degrees",
                what(name)
            );
        }
    }
}

/// The degrees ≤ p of `planes` planes (each vector's, one after the other) of degree q.
fn first_degrees(block: &[f64], planes: usize, p: usize, q: usize) -> Vec<f64> {
    let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
    assert_eq!(block.len() % (planes * stride), 0);
    block
        .chunks_exact(stride)
        .flat_map(|plane| plane[..len].iter().copied())
        .collect()
}

/// `got`, planes of degree q, holds `want`'s planes of degree p in its first degrees and zero
/// above.
fn check_first_degrees(got: &[f64], want: &[f64], planes: usize, p: usize, q: usize, what: &str) {
    let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
    assert_eq!(got.len() / stride, want.len() / len, "{what}: planes");
    assert_eq!(got.len() % (planes * stride), 0, "{what}: planes");
    for (got, want) in got.chunks_exact(stride).zip(want.chunks_exact(len)) {
        assert!(got[..len] == *want, "{what}: the first degrees");
        assert!(
            got[len..].iter().all(|&x| x == 0.0),
            "{what}: above the degree given"
        );
    }
}

/// The rule's largest degree without a tolerance is the calibrated plateau at its tolerance.
#[test]
fn the_rules_degree_is_the_calibrated_plateau() {
    use tetraleaf_tables::helmholtz::plane_wave::merge::{
        MAX_PLANE_WAVE_DEGREE, PLANE_WAVE_MIN_TOLERANCE,
    };
    assert_eq!(
        DegreeRule::CALIBRATED.plateau(PLANE_WAVE_MIN_TOLERANCE),
        MAX_PLANE_WAVE_DEGREE
    );
}

#[test]
fn named_precisions() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    // Levels 0 and 1 ignored, levels beyond the list none.
    let named = PlaneWavePrecision::PerLevel(vec![Some(Iprec3), Some(Iprec3), Some(Iprec3)]);
    let op = operator(k, ChargeKind::Real, 1, named.clone());
    assert_eq!(
        precisions(&op),
        [None, None, Some(Iprec3), None, None, None]
    );
    assert_eq!(op.m2l_on(3), HelmholtzM2l::Rotation);
    // Named after `with_m2l`, the same.
    let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
    let after = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_m2l(HelmholtzM2l::PlaneWave, 0)
        .with_plane_wave_precision(named);
    assert_eq!(precisions(&after), precisions(&op));
    // κ₂ = 2 k r₂ = 100 lies outside the tables (Re κ < 16π): RCR there whatever is named.
    let far = Wavenumber::new(400.0, 0.0).unwrap();
    let all = PlaneWavePrecision::PerLevel(vec![Some(Iprec1); 6]);
    let op = operator(far, ChargeKind::Real, 1, all);
    assert_eq!(
        precisions(&op),
        [None, None, None, Some(Iprec1), Some(Iprec1), Some(Iprec1)]
    );
}

#[test]
fn the_split_is_a_setting() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let op = operator(k, ChargeKind::Real, 1, PlaneWavePrecision::Rule);
    assert_eq!(op.plane_wave_split(), PlaneWaveSplit::Auto);
    assert_eq!(PlaneWaveSplit::default(), PlaneWaveSplit::Auto);
    // Kept through a later choice of the tables, and before `with_m2l` alike.
    for split in [PlaneWaveSplit::Parents, PlaneWaveSplit::Children] {
        let op = operator(k, ChargeKind::Real, 1, PlaneWavePrecision::Rule)
            .with_plane_wave_split(split)
            .with_plane_wave_raise(PlaneWaveRaise::Rule);
        assert_eq!(op.plane_wave_split(), split);
        let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
        let before = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
            .unwrap()
            .with_plane_wave_split(split)
            .with_m2l(HelmholtzM2l::PlaneWave, 0);
        assert_eq!(before.plane_wave_split(), split);
        assert_eq!(before.plane_wave_counts(), PlaneWaveCounts::default());
    }
}

#[test]
fn the_pair_body_is_the_pair_translation() {
    let geometry = MergeGeometry::new();
    // One plane (real k, real charges) and two (complex k); Yukawa (CH2.1d2) one real plane
    // per charge column, real and complex charges (2m columns), one real local plane each.
    for (re, im, kind) in [
        (20.0, 0.0, ChargeKind::Real),
        (20.0, 3.0, ChargeKind::Complex),
        (0.0, 20.0, ChargeKind::Real),
        (0.0, 20.0, ChargeKind::Complex),
    ] {
        let k = Wavenumber::new(re, im).unwrap();
        let mut op = operator(k, kind, 2, PlaneWavePrecision::Rule);
        let yukawa = re == 0.0;
        let densities = op.densities();
        // The tables' planes and vectors, and the local's planes.
        let (planes, m, local_planes) = if yukawa {
            (1, densities.columns(), 1)
        } else {
            (densities.multipole_planes(), densities.vectors(), 2)
        };
        let mut rng = SplitMix64::new(7);
        for (level, &p) in DEGREES.iter().enumerate().take(5).skip(2) {
            let n = Layout::new(p).len();
            let precision = op.plane_wave_precision(level).expect("a level with waves");
            let k_hat = Complex::new(re * 0.5, im * 0.5) * 0.5f64.powi(level as i32);
            let merge = MergeLevel::<f64>::new(k_hat, p, precision, &geometry).unwrap();
            let mut scratch = merge.tables().scratch();
            let multipole: Vec<f64> = (0..op.multipole_size(level))
                .map(|_| rng.signed())
                .collect();
            // At opt-level 0 (`tetraleaf_unoptimized`) every offset of the finest level, every
            // fourth elsewhere; every offset of every level in optimised builds.
            let step = if cfg!(tetraleaf_unoptimized) && level < 4 {
                4
            } else {
                1
            };
            for d in (0..M2L_OFFSET_COUNT).step_by(step) {
                let (source, target) = pair(level, d);
                let start: Vec<f64> = (0..op.local_size(level)).map(|_| rng.signed()).collect();
                let mut got = start.clone();
                op.m2l(source, target, d, &multipole, &mut got);
                let direction =
                    PlaneWaveTables::<f64>::pair_direction(d, morton::child_index(target));
                let mut want = start;
                for v in 0..m {
                    merge.tables().m2l(
                        d,
                        direction,
                        &multipole[v * planes * n..(v + 1) * planes * n],
                        planes,
                        &mut want[v * local_planes * n..(v + 1) * local_planes * n],
                        &mut scratch,
                    );
                }
                assert!(
                    got == want,
                    "k = {re} + {im}i, level {level}, d = {d}: not the pair translation"
                );
            }
        }
    }
}

/// Auto with the exponential M2L (Helmholtz CH6.2h) on `DEGREES` at k, the crossover `d_b`
/// and the smallest degree `d_pw` named, at `tolerance`.
fn auto(
    k: Wavenumber,
    tolerance: Option<f64>,
    d_b: usize,
    d_pw: Option<usize>,
    on: bool,
) -> HelmholtzOperator<f64> {
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    HelmholtzOperator::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_plane_wave_tolerance(tolerance)
        .with_m2l_max_degree(Some(d_b))
        .with_m2l_plane_wave_min_degree(d_pw)
        .with_auto_plane_wave(on)
        .with_m2l(HelmholtzM2l::Auto, usize::MAX)
}

fn methods(op: &HelmholtzOperator<f64>) -> Vec<HelmholtzM2l> {
    (2..op.nlevels()).map(|l| op.m2l_on(l)).collect()
}

/// Auto's rule with waves: the exponential M2L from the smallest degree where the precision
/// rule gives a quadrature (ε 10⁻³ and 10⁻⁶; at 10⁻⁸ at the resolving degree, Helmholtz
/// CH6.1g), Batched at or below the crossover on the others, RCR else; off, with no
/// quadrature (ε below 10⁻⁸) or with the smallest degree above every level's, Auto's levels
/// and tables as before; at 10⁻⁷ (D8's bound lifted there by CH6.1h's sign-off) and 10⁻⁸ the
/// waves at the resolving degree.
#[test]
fn auto_takes_the_waves_by_its_rule() {
    use HelmholtzM2l::{Batched, PlaneWave, Rotation};
    // κ_l = 20 · 2⁻ˡ in the tables on every level; DEGREES 6, 10, 15, 22 on levels 2–5
    // (crossover 6: Batched's tables at p ≥ 10 take seconds to build in debug).
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    // CH6.1e's rule gives iprec 2 at both tolerances (the same waves).
    for tolerance in [1e-3, 1e-6] {
        for (d_b, d_pw, want) in [
            (6, 10, [Batched, PlaneWave, PlaneWave, PlaneWave]),
            (6, 16, [Batched, Rotation, Rotation, PlaneWave]),
            (6, 15, [Batched, Rotation, PlaneWave, PlaneWave]),
            // The exponential M2L first where both apply.
            (6, 0, [PlaneWave; 4]),
            (6, 23, [Batched, Rotation, Rotation, Rotation]),
        ] {
            let case = format!("ε {tolerance:e}, d_b {d_b}, d_pw {d_pw}");
            let op = auto(k, Some(tolerance), d_b, Some(d_pw), true);
            assert_eq!(methods(&op), want, "{case}");
            assert_eq!(op.m2l_choice(), HelmholtzM2l::Auto);
            assert_eq!(op.plane_wave_min_degree(), Some(d_pw));
            assert_eq!(op.max_degree(), Some(d_b));
            // The rule's precisions on the levels with waves.
            let rule = select(Complex::new(10.0, 0.0), &DEGREES, Some(tolerance));
            for (level, &on) in want.iter().enumerate() {
                let expected = (on == PlaneWave).then_some(rule[level + 2]).flatten();
                assert_eq!(op.plane_wave_precision(level + 2), expected, "{case}");
            }
            // The levels with waves take no batched tables.
            let batched = want.iter().filter(|&&m| m == Batched).count();
            assert_eq!(op.batched_bytes() > 0, batched > 0, "{case}");
            assert_eq!(
                op.plane_wave_bytes() > 0,
                want.contains(&PlaneWave),
                "{case}"
            );
        }
    }
    // Off, below the rule's tolerances, or above every degree: Auto as before, its tables
    // included.
    let before = auto(k, Some(1e-6), 6, Some(10), false);
    let want: Vec<HelmholtzM2l> = DEGREES[2..]
        .iter()
        .map(|&p| if p <= 6 { Batched } else { Rotation })
        .collect();
    assert_eq!(methods(&before), want);
    for (case, op) in [
        ("ε 1e-9", auto(k, Some(1e-9), 6, Some(10), true)),
        ("d_pw 23", auto(k, Some(1e-6), 6, Some(23), true)),
    ] {
        assert_eq!(methods(&op), want, "{case}");
        assert_eq!(degrees(&op), DEGREES, "{case}");
        assert_eq!(op.batched_bytes(), before.batched_bytes(), "{case}");
        assert_eq!(op.plane_wave_bytes(), 0, "{case}");
    }
    assert_eq!(before.plane_wave_bytes(), 0);
    // At 10⁻⁸ (Helmholtz CH6.1g, D8's bound lifted there) and 10⁻⁷ (CH6.1h): iprec 3 on the
    // levels of degree at least d_pw, each raised to max(p_l, 32) or max(p_l, 28); Batched
    // on level 2 at its own degree.
    for (tolerance, d) in [(1e-8, 32), (1e-7, 28)] {
        let op = auto(k, Some(tolerance), 6, Some(10), true);
        assert_eq!(methods(&op), [Batched, PlaneWave, PlaneWave, PlaneWave]);
        assert_eq!(degrees(&op), [0, 0, 6, d, d, d]);
        assert_eq!(
            precisions(&op),
            [None, None, None, Some(Iprec3), Some(Iprec3), Some(Iprec3)]
        );
        assert!(op.batched_bytes() > 0);
    }
    // Off, the smallest degree is not reported; the setting before or after `with_m2l`.
    assert_eq!(
        auto(k, Some(1e-6), 6, None, false).plane_wave_min_degree(),
        None
    );
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let after = HelmholtzOperator::<f64>::new(k, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_m2l(HelmholtzM2l::Auto, usize::MAX)
        .with_m2l_max_degree(Some(6))
        .with_plane_wave_tolerance(Some(1e-6))
        .with_auto_plane_wave(true)
        .with_m2l_plane_wave_min_degree(Some(10));
    assert_eq!(
        methods(&after),
        methods(&auto(k, Some(1e-6), 6, Some(10), true))
    );
    // Another setting ignores it.
    let rotation = after.with_m2l(HelmholtzM2l::Rotation, 0);
    assert_eq!(methods(&rotation), [Rotation; 4]);
    assert_eq!(rotation.plane_wave_min_degree(), None);
}

/// The rule's smallest degree follows the kernel's ISA, as the crossover does; strongly
/// damped levels (Im κ_l from 5π) run without waves; f32 never takes them.
#[test]
fn auto_waves_by_the_machine_class_and_the_damping() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    for isa in [Isa::Scalar, Isa::detect()] {
        let op = auto(k, Some(1e-6), 6, None, true)
            .with_m2l_max_degree(None)
            .with_p2p(P2pChoice::Isa(isa))
            .unwrap();
        assert_eq!(
            op.plane_wave_min_degree(),
            Some(auto_plane_wave_min_degree(isa, 2))
        );
        assert_eq!(op.max_degree(), Some(auto_batched_max_degree(isa, 2)));
    }
    // κ_l = (20 + 100i) 2⁻ˡ: Im κ₂ = 25 above 5π, Im κ₃ = 12.5 below; both in the tables.
    let damped = Wavenumber::new(20.0, 100.0).unwrap();
    let rule = select(Complex::new(10.0, 50.0), &DEGREES, Some(1e-6));
    assert!(rule[2].is_some() && rule[3].is_some());
    const { assert!(25.0 >= AUTO_PLANE_WAVE_MAX_IM_KAPPA && 12.5 < AUTO_PLANE_WAVE_MAX_IM_KAPPA) };
    let op = auto(damped, Some(1e-6), 0, Some(0), true);
    assert_eq!(op.m2l_on(2), HelmholtzM2l::Rotation);
    assert_eq!(op.m2l_on(3), HelmholtzM2l::PlaneWave);
    // PlaneWave itself keeps the level.
    let densities = Densities::new(damped.kind(), ChargeKind::Complex, 1);
    let named = HelmholtzOperator::<f64>::new(damped, densities, &domain(), &DEGREES, false, 8)
        .unwrap()
        .with_plane_wave_tolerance(Some(1e-6))
        .with_m2l(HelmholtzM2l::PlaneWave, 0);
    assert_eq!(named.m2l_on(2), HelmholtzM2l::PlaneWave);
    // f32: none, at degrees within f32's range (Helmholtz CH7.7: CH2.3b's degree 22 is refused).
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let refused = HelmholtzOperator::<f32>::new(k, densities, &domain(), &DEGREES, false, 8).err();
    assert!(
        matches!(refused, Some(OperatorError::Range(e)) if e.width == Width::F32),
        "{refused:?}"
    );
    let narrow: Vec<usize> = DEGREES.iter().map(|&d| d.min(17)).collect();
    let single = HelmholtzOperator::<f32>::new(k, densities, &domain(), &narrow, false, 8)
        .unwrap()
        .with_plane_wave_tolerance(Some(1e-6))
        .with_m2l_plane_wave_min_degree(Some(0))
        .with_auto_plane_wave(true)
        .with_m2l(HelmholtzM2l::Auto, usize::MAX);
    assert_eq!(single.plane_wave_min_degree(), None);
    assert!((2..single.nlevels()).all(|l| single.m2l_on(l) != HelmholtzM2l::PlaneWave));
}

/// The smallest degree is one above Batched's crossover, but 12 on AVX-512 with two planes.
#[test]
fn the_plane_wave_degrees_follow_the_crossovers() {
    for isa in [Isa::Scalar, Isa::Avx2, Isa::Avx512, Isa::Neon] {
        for planes in [1, 2] {
            let want = match (isa, planes) {
                (Isa::Avx512, 2) => 12,
                _ => auto_batched_max_degree(isa, planes) + 1,
            };
            assert_eq!(auto_plane_wave_min_degree(isa, planes), want, "{isa:?}");
            assert!(want <= auto_batched_max_degree(isa, planes) + 1);
        }
    }
}

/// The M2L per level before the tables (Helmholtz CH2.1d3c2): `planned_m2l` on an unbuilt operator
/// is `m2l_on` after `build_tables`, level for level, and the built operator's own `planned_m2l`
/// too, and `planned_level_work` the built `level_work` (Helmholtz CHA.7e2): on Yukawa under Auto (10⁻⁶ and 10⁻⁷; the machine's, free and dear waves and a split by
/// wave count; a sparse level that Batched's term leaves to Rotation; a dense budget of 0) and on
/// real k under Auto, PlaneWave, Batched and Rotation. Some Yukawa level runs each of the waves, Batched and Rotation.
#[test]
fn the_planned_m2l_is_the_m2l_run() {
    let unbuilt = |k: Wavenumber| {
        let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
        HelmholtzOperator::<f64>::unbuilt(
            k,
            densities,
            &domain(),
            &DEGREES,
            false,
            8,
            DEFAULT_BLOCK_BUDGET,
        )
        .unwrap()
    };
    let check = |name: &str, op: HelmholtzOperator<f64, Unbuilt>| {
        let planned = op.planned_m2l();
        // The cost model's levels before the tables (Helmholtz CHA.7e2): the built ones.
        let work = [false, true].map(|pairs| op.planned_level_work(pairs));
        let op = op.build_tables();
        let run: Vec<HelmholtzM2l> = (0..op.nlevels()).map(|l| op.m2l_on(l)).collect();
        assert_eq!(planned, run, "{name}");
        assert_eq!(op.planned_m2l(), run, "{name}, built");
        assert_eq!(
            work,
            [false, true].map(|pairs| op.level_work(pairs)),
            "{name}: level work"
        );
        run
    };
    // Level 3 sparse (one pair per box), the others dense.
    let shapes: Vec<LevelShape> = (0..DEGREES.len())
        .map(|l| match l {
            3 => LevelShape {
                pairs: 64,
                targets: 64,
            },
            _ => LevelShape {
                pairs: 512 * 189,
                targets: 512,
            },
        })
        .collect();
    let yukawa = Wavenumber::new(0.0, 20.0).unwrap();
    let split = YukawaM2lCosts {
        waves: [0.0, 0.0, 1.0],
        rotation: [0.0, 100.0, 0.0],
        batched: [0.0; 4],
    };
    // Every cost at 10⁻⁶ with and without the sparse level; at 10⁻⁷ (raised waves) the machine's
    // and free waves; the budget of 0 at the machine's costs (each build costs seconds in debug).
    let mut cases: Vec<(f64, Option<YukawaM2lCosts>, &str, usize, bool)> = Vec::new();
    for (costs, name) in [
        (None, "machine"),
        (Some(FREE_WAVES), "free"),
        (Some(DEAR_WAVES), "dear"),
        (Some(split), "split"),
    ] {
        for sparse in [false, true] {
            cases.push((1e-6, costs, name, DEFAULT_DENSE_BUDGET, sparse));
        }
    }
    cases.push((1e-6, None, "machine", 0, true));
    cases.push((1e-7, None, "machine", DEFAULT_DENSE_BUDGET, true));
    cases.push((1e-7, Some(FREE_WAVES), "free", DEFAULT_DENSE_BUDGET, true));
    let mut seen = Vec::new();
    for (epsilon, costs, name, budget, sparse) in cases {
        let op = unbuilt(yukawa)
            .with_plane_wave_tolerance(Some(epsilon))
            .with_yukawa_m2l_costs(costs)
            .with_level_shapes(sparse.then(|| shapes.clone()))
            .with_m2l(HelmholtzM2l::Auto, budget);
        seen.extend(check(
            &format!("Yukawa, {epsilon:e}, {name}, budget {budget}, sparse {sparse}"),
            op,
        ));
    }
    for m2l in [
        HelmholtzM2l::PlaneWave,
        HelmholtzM2l::Batched,
        HelmholtzM2l::Rotation,
    ] {
        assert!(seen.contains(&m2l), "no Yukawa level ran {m2l:?}");
    }
    let real = Wavenumber::new(40.0, 0.0).unwrap();
    // Real k: every setting but Dense and Classes, whose levels `select_for` gives alike, at 10⁻⁴,
    // and Auto at 10⁻⁷ (raised waves).
    for (m2l, epsilon) in [
        (HelmholtzM2l::Auto, 1e-4),
        (HelmholtzM2l::Auto, 1e-7),
        (HelmholtzM2l::PlaneWave, 1e-4),
        (HelmholtzM2l::Batched, 1e-4),
        (HelmholtzM2l::Rotation, 1e-4),
    ] {
        let op = unbuilt(real)
            .with_plane_wave_tolerance(Some(epsilon))
            .with_level_shapes(Some(shapes.clone()))
            .with_m2l(m2l, DEFAULT_DENSE_BUDGET);
        check(&format!("real k, {m2l:?}, {epsilon:e}"), op);
    }
}
