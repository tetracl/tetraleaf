//! The pruning of Yukawa's coarse levels (Helmholtz CH2.3a; docs/design/helmholtz-fmm-proposal.md
//! §5.5): `pruned_levels` against its closed form by hand, monotone in κ and in θ_D ε, never the
//! coarsest occupied leaf's level or beyond, on complex k the same levels as on Yukawa at κ = Im k
//! (Helmholtz CH5.1a), nothing for real k; `Pruning`'s refusals; the operator's pair bodies on
//! pruned levels doing nothing (M2L, M2M, L2L, P2M, L2P, P2L, M2P), on the others the unpruned
//! operator's bits, with no M2L table on a pruned level; on complex k no diagonal level on a pruned
//! level, and each level's regime (Helmholtz CH5.1a); the second clause by the points' spacing
//! (Helmholtz CH2.3g) by hand, at least the first clause, the leaves' levels included.

use tetraleaf_exec::geometry::{Domain, radius};
use tetraleaf_exec::helmholtz::rules::{
    DEFAULT_PRUNING_THRESHOLD, pruned_levels, pruned_levels_by_spacing,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Densities, HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator, Pruning,
    PruningError, Regime, Wavenumber,
};
use tetraleaf_octree::{MortonKey, PhysicalBox, morton};
use tetraleaf_plan::operator::{FmmSizes, PairOperator};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;

use super::common::{Signed, SplitMix64};

fn domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
}

fn yukawa(kappa: f64) -> Wavenumber {
    Wavenumber::new(0.0, kappa).unwrap()
}

/// The rule's ratio on `level` against a leaf on `leaf_level`, restated.
fn ratio(kappa: f64, level: usize, leaf_level: usize) -> f64 {
    let (w, leaf) = (
        2.0 * radius(level, &domain()),
        2.0 * radius(leaf_level, &domain()),
    );
    (-kappa * (w - leaf)).exp() * leaf / w
}

#[test]
fn the_rule_by_hand() {
    // κD = 100, leaves on level 4: level 2's ratio e^{−18.75} / 4 ≈ 1.8e-9, level 3's
    // e^{−6.25} / 2 ≈ 9.7e-4.
    assert!((ratio(100.0, 2, 4) - (-18.75f64).exp() / 4.0).abs() < 1e-22);
    assert!((ratio(100.0, 3, 4) - (-6.25f64).exp() / 2.0).abs() < 1e-17);
    assert_eq!(pruned_levels(&yukawa(100.0), &domain(), 1e-6, 1.0, 4), 3);
    // At 10⁻³ level 3 goes too: every level above the leaves' (never the leaves' own).
    assert_eq!(pruned_levels(&yukawa(100.0), &domain(), 1e-3, 1.0, 4), 4);
    // κD = 10, leaves on level 3: level 1 e^{−3.75} / 4 ≈ 5.9e-3 stays, level 0
    // e^{−8.75} / 8 ≈ 2.0e-5 goes at ε = 10⁻³.
    assert!(ratio(10.0, 1, 3) > 1e-3 && ratio(10.0, 0, 3) <= 1e-3);
    assert_eq!(pruned_levels(&yukawa(10.0), &domain(), 1e-3, 1.0, 3), 1);
    // θ_D scales the bound: at θ_D = 10 level 1 goes as well.
    assert!(ratio(10.0, 1, 3) <= 1e-2);
    assert_eq!(pruned_levels(&yukawa(10.0), &domain(), 1e-3, 10.0, 3), 2);
    // A domain twice as wide is κD doubled.
    let wide = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 2.0, 2.0, 2.0])).unwrap();
    assert_eq!(
        pruned_levels(&yukawa(5.0), &wide, 1e-3, 10.0, 3),
        pruned_levels(&yukawa(10.0), &domain(), 1e-3, 10.0, 3)
    );
}

/// The second clause's ratio on `level` at the spacing `s`, restated.
fn spacing_ratio(kappa: f64, level: usize, s: f64) -> f64 {
    let w = 2.0 * radius(level, &domain());
    (-kappa * (w - s)).exp() * s / w
}

#[test]
fn the_spacing_clause_by_hand() {
    // κD = 1000, leaves from level 3 (w = 1/8) with 64 points each: s = 1/32. Level 3's ratio
    // e^{−1000 · 3/32} / 4 ≈ 1.4e-41, level 5's (w = 1/32 = s) 1: levels 0–4 go at 10⁻⁶.
    let s = 0.125 / 4.0;
    assert!((spacing_ratio(1000.0, 3, s) - (-1000.0f64 * 3.0 / 32.0).exp() / 4.0).abs() < 1e-50);
    assert_eq!(spacing_ratio(1000.0, 5, s), 1.0);
    let k = yukawa(1000.0);
    assert_eq!(pruned_levels(&k, &domain(), 1e-6, 1.0, 3), 3);
    assert_eq!(
        pruned_levels_by_spacing(&k, &domain(), 1e-6, 1.0, 3, 7, 64.0),
        5
    );
    // At most one point per leaf the spacing is w_c, where the leaf level's ratio is 1: the first
    // clause's levels alone.
    assert_eq!(
        pruned_levels_by_spacing(&k, &domain(), 1e-6, 1.0, 3, 7, 1.0),
        3
    );
    assert_eq!(
        pruned_levels_by_spacing(&k, &domain(), 1e-6, 1.0, 3, 7, 0.0),
        3
    );
    // Real k prunes nothing.
    let real = Wavenumber::new(1000.0, 0.0).unwrap();
    assert_eq!(
        pruned_levels_by_spacing(&real, &domain(), 1e-6, 1.0, 3, 7, 64.0),
        0
    );
    // Exactly the levels whose ratio is within the bound, at least the first clause's, monotone in
    // the mean, κ and θ_D ε; every level may go.
    for kappa in [1.0, 10.0, 100.0, 300.0, 1000.0, 1e4] {
        for leaf_level in 0..6 {
            let nlevels = leaf_level + 3;
            for epsilon in [1e-3, 1e-6, 1e-8] {
                let mut last = 0;
                for mean in [0.0, 1.0, 2.0, 8.0, 64.0, 512.0] {
                    let k = yukawa(kappa);
                    let n = pruned_levels_by_spacing(
                        &k,
                        &domain(),
                        epsilon,
                        DEFAULT_PRUNING_THRESHOLD,
                        leaf_level,
                        nlevels,
                        mean,
                    );
                    let first = pruned_levels(
                        &k,
                        &domain(),
                        epsilon,
                        DEFAULT_PRUNING_THRESHOLD,
                        leaf_level,
                    );
                    assert!(
                        n >= first && n >= last && n <= nlevels,
                        "κ {kappa}, mean {mean}"
                    );
                    let s = 2.0 * radius(leaf_level, &domain()) / f64::max(mean, 1.0).cbrt();
                    for l in first..nlevels {
                        let within =
                            spacing_ratio(kappa, l, s) <= DEFAULT_PRUNING_THRESHOLD * epsilon;
                        assert_eq!(l < n, within, "κ {kappa}, mean {mean}, level {l}");
                    }
                    last = n;
                }
            }
        }
    }
}

#[test]
fn the_rule_is_monotone_and_stays_above_the_leaves() {
    let kappas = [0.01, 0.1, 1.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 1e4];
    let bounds = [1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0];
    for leaf_level in 0..10 {
        for epsilon in [1e-3, 1e-6, 1e-8] {
            let mut last = 0;
            for kappa in kappas {
                let n = pruned_levels(&yukawa(kappa), &domain(), epsilon, 1.0, leaf_level);
                assert!(n >= last, "κ {kappa}, leaf level {leaf_level}, ε {epsilon}");
                assert!(n <= leaf_level, "κ {kappa}, leaf level {leaf_level}");
                // Exactly the levels whose ratio is within the bound.
                for l in 0..leaf_level {
                    let within = ratio(kappa, l, leaf_level) <= epsilon;
                    assert_eq!(l < n, within, "κ {kappa}, level {l} of {leaf_level}");
                }
                last = n;
            }
        }
        for kappa in kappas {
            let mut last = 0;
            for theta in bounds {
                let n = pruned_levels(&yukawa(kappa), &domain(), 1e-6, theta, leaf_level);
                assert!(n >= last, "θ_D {theta}, κ {kappa}, leaf level {leaf_level}");
                last = n;
            }
        }
    }
}

#[test]
fn every_decaying_k_prunes_by_its_imaginary_part() {
    // Complex k (Helmholtz CH5.1a; proposal §5.6): the rule with κ = Im k, so Re k changes nothing.
    for leaf_level in [3, 4, 6, 8] {
        for epsilon in [1e-3, 1e-6, 1e-8] {
            for kappa in [0.1, 10.0, 30.0, 100.0, 300.0, 1000.0] {
                let want = pruned_levels(&yukawa(kappa), &domain(), epsilon, 1.0, leaf_level);
                for re in [1.0, 30.0, 500.0, 1e4] {
                    let k = Wavenumber::new(re, kappa).unwrap();
                    assert_eq!(
                        pruned_levels(&k, &domain(), epsilon, 1.0, leaf_level),
                        want,
                        "k {re} + {kappa}i, leaf level {leaf_level}, ε {epsilon}"
                    );
                }
            }
        }
    }
    // κD = 100 on a complex k: the same three levels as Yukawa's by hand above.
    let k = Wavenumber::new(30.0, 100.0).unwrap();
    assert_eq!(pruned_levels(&k, &domain(), 1e-6, 1.0, 4), 3);
    // Real k does not decay: nothing, whatever the threshold.
    for re in [1.0, 100.0, 1000.0] {
        let k = Wavenumber::new(re, 0.0).unwrap();
        assert_eq!(pruned_levels(&k, &domain(), 1e-3, 1e10, 8), 0, "k {re}");
    }
    // A threshold small enough prunes nothing; a leaf on level 0 leaves nothing above it.
    assert_eq!(pruned_levels(&yukawa(100.0), &domain(), 1e-6, 1e-200, 4), 0);
    assert_eq!(pruned_levels(&yukawa(1e4), &domain(), 1e-3, 1.0, 0), 0);
    let k = Wavenumber::new(100.0, 1e4).unwrap();
    assert_eq!(pruned_levels(&k, &domain(), 1e-3, 1.0, 0), 0);
}

#[test]
fn the_threshold_is_checked() {
    // The default since Helmholtz CH2.3c: the calibrated threshold, itself a valid one.
    assert_eq!(
        Pruning::default(),
        Pruning::Threshold(DEFAULT_PRUNING_THRESHOLD)
    );
    assert_eq!(Pruning::default().check(), Ok(()));
    assert_eq!(Pruning::Off.check(), Ok(()));
    assert_eq!(Pruning::Threshold(0.5).check(), Ok(()));
    for theta in [0.0, -1.0, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            Pruning::Threshold(theta).check(),
            Err(PruningError::Threshold(theta))
        );
    }
    assert!(matches!(
        Pruning::Threshold(f64::NAN).check(),
        Err(PruningError::Threshold(t)) if t.is_nan()
    ));
}

/// A source and a target on `level` whose offset is the V-list offset d.
fn pair(level: usize, d: usize) -> (MortonKey, MortonKey) {
    let offset = m2l_offsets()[d];
    let target = offset.map(|x| x.max(0) as usize);
    let source: [usize; 3] = core::array::from_fn(|a| (target[a] as i64 - offset[a]) as usize);
    let key = |i: [usize; 3]| morton::from_index_and_level(i, level);
    (key(source), key(target))
}

/// Every M2L pair body on `level` (every fifth offset), then the M2M from a child on `level`
/// and the L2L to it, each added to random outputs.
fn pair_outputs(op: &mut HelmholtzOperator<f64>, level: usize) -> Vec<f64> {
    let mut rng = SplitMix64::new(23);
    let mut out = Vec::new();
    let multipole: Vec<f64> = (0..op.multipole_size(level))
        .map(|_| rng.signed())
        .collect();
    for d in (0..M2L_OFFSET_COUNT).step_by(5) {
        let (source, target) = pair(level, d);
        let mut local: Vec<f64> = (0..op.local_size(level)).map(|_| rng.signed()).collect();
        op.m2l(source, target, d, &multipole, &mut local);
        out.extend(local);
    }
    let child = morton::from_index_and_level([1, 0, 1], level);
    let parent = morton::parent(child).expect("level ≥ 1");
    let octant = morton::child_index(child);
    let mut up: Vec<f64> = (0..op.multipole_size(level - 1))
        .map(|_| rng.signed())
        .collect();
    op.m2m(child, parent, octant, &multipole, &mut up);
    out.extend(up);
    let local: Vec<f64> = (0..op.local_size(level - 1))
        .map(|_| rng.signed())
        .collect();
    let mut down: Vec<f64> = (0..op.local_size(level)).map(|_| rng.signed()).collect();
    op.l2l(parent, child, octant, &local, &mut down);
    out.extend(down);
    out
}

/// The outputs `pair_outputs` starts from: the same random values, nothing added.
fn untouched(op: &HelmholtzOperator<f64>, level: usize) -> Vec<f64> {
    let mut rng = SplitMix64::new(23);
    let mut out = Vec::new();
    let _multipole: Vec<f64> = (0..op.multipole_size(level))
        .map(|_| rng.signed())
        .collect();
    for _ in (0..M2L_OFFSET_COUNT).step_by(5) {
        out.extend((0..op.local_size(level)).map(|_| rng.signed()));
    }
    out.extend((0..op.multipole_size(level - 1)).map(|_| rng.signed()));
    let _local: Vec<f64> = (0..op.local_size(level - 1))
        .map(|_| rng.signed())
        .collect();
    out.extend((0..op.local_size(level)).map(|_| rng.signed()));
    out
}

fn same(what: &str, a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len(), "{what}");
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert!(
            x.to_bits() == y.to_bits(),
            "{what}: value {i}: {x:e} against {y:e}"
        );
    }
}

#[test]
fn the_operator_skips_the_pruned_levels() {
    let k = yukawa(100.0);
    let degrees = [0, 0, 6, 6, 5, 4];
    let densities = Densities::new(k.kind(), ChargeKind::Real, 1);
    for m2l in [HelmholtzM2l::Rotation, HelmholtzM2l::Dense] {
        let build = |pruned: usize| {
            HelmholtzOperator::<f64>::unbuilt(
                k,
                densities,
                &domain(),
                &degrees,
                false,
                8,
                DEFAULT_BLOCK_BUDGET,
            )
            .unwrap()
            .with_m2l(m2l, 1 << 30)
            .with_pruned_levels(pruned)
            .build_tables()
        };
        let (mut op, mut full) = (build(3), build(0));
        assert_eq!((op.pruned_levels(), full.pruned_levels()), (3, 0));
        for level in 2..degrees.len() {
            let what = format!("{m2l:?}, level {level}");
            // No M2L table on a pruned level (RCR's, or Dense's: the budget holds every level).
            let tables = op.tables().has_m2l(level) || op.m2l_on(level) == HelmholtzM2l::Dense;
            assert_eq!(tables, level >= 3, "{what}");
            let got = pair_outputs(&mut op, level);
            if level < 3 {
                // M2L into level 2, M2M into level 1, L2L out of level 1: nothing added.
                same(&what, &got, &untouched(&op, level));
            } else if level == 3 {
                // M2L on level 3 and the M2M from it as unpruned; the M2M into level 2 does
                // nothing, and so does the L2L out of it.
                let want = pair_outputs(&mut full, level);
                let n = got.len() - op.multipole_size(2) - op.local_size(3);
                same(&what, &got[..n], &want[..n]);
                same(&what, &got[n..], &untouched(&op, level)[n..]);
            } else {
                same(&what, &got, &pair_outputs(&mut full, level));
            }
        }
    }
}

/// The leaf pair bodies (P2M and L2P of a leaf, P2L into a box from a leaf on the level above,
/// M2P from a box on the level below) with their target on `level`, each added to random
/// outputs, on random points (leaf units) and charges: four sources and three targets.
fn leaf_outputs(op: &mut HelmholtzOperator<f64>, level: usize) -> Vec<f64> {
    let mut rng = SplitMix64::new(31);
    let mut values = |n: usize| -> Vec<f64> { (0..n).map(|_| rng.signed()).collect() };
    let sources = values(4 * op.source_point_size());
    let inputs = values(3 * op.target_input_point_size());
    let below: Vec<f64> = values(op.multipole_size(level + 1));
    let leaf = morton::from_index_and_level([1, 2, 1], level);
    let above = morton::from_index_and_level([1, 0, 0], level - 1);
    let fine = morton::from_index_and_level([7, 2, 3], level + 1);
    let mut out = Vec::new();
    let mut multipole = values(op.multipole_size(level));
    op.p2m(leaf, &sources, &mut multipole);
    out.extend(multipole);
    let local = values(op.local_size(level));
    let mut output = values(3 * op.target_output_point_size());
    op.l2p(leaf, &local, &inputs, &mut output);
    out.extend(output);
    let mut local = values(op.local_size(level));
    op.p2l(above, leaf, &sources, &mut local);
    out.extend(local);
    let mut output = values(3 * op.target_output_point_size());
    op.m2p(fine, leaf, &below, &inputs, &mut output);
    out.extend(output);
    out
}

/// The outputs `leaf_outputs` starts from: the same random values, nothing added.
fn leaf_untouched(op: &HelmholtzOperator<f64>, level: usize) -> Vec<f64> {
    let mut rng = SplitMix64::new(31);
    let mut values = |n: usize| -> Vec<f64> { (0..n).map(|_| rng.signed()).collect() };
    let _sources = values(4 * op.source_point_size());
    let _inputs = values(3 * op.target_input_point_size());
    let _below = values(op.multipole_size(level + 1));
    let mut out = values(op.multipole_size(level));
    let _local = values(op.local_size(level));
    out.extend(values(3 * op.target_output_point_size()));
    out.extend(values(op.local_size(level)));
    out.extend(values(3 * op.target_output_point_size()));
    out
}

#[test]
fn the_leaf_pair_bodies_skip_the_pruned_levels() {
    let k = yukawa(100.0);
    let degrees = [0, 0, 6, 6, 5, 4];
    for (charges, gradients) in [(ChargeKind::Real, true), (ChargeKind::Complex, false)] {
        let densities = Densities::new(k.kind(), charges, 1);
        let build = |pruned: usize| {
            HelmholtzOperator::<f64>::unbuilt(
                k,
                densities,
                &domain(),
                &degrees,
                gradients,
                8,
                DEFAULT_BLOCK_BUDGET,
            )
            .unwrap()
            .with_pruned_levels(pruned)
            .build_tables()
        };
        let (mut op, mut full) = (build(3), build(0));
        let what = format!("{charges:?}, gradients {gradients}");
        // Level 2 pruned: nothing added; level 3 and 4 the unpruned operator's bits (P2L into
        // level 3 from a leaf on the pruned level 2 runs: its target is unpruned).
        same(
            &format!("{what}, level 2"),
            &leaf_outputs(&mut op, 2),
            &leaf_untouched(&op, 2),
        );
        assert_ne!(
            leaf_outputs(&mut full, 2),
            leaf_untouched(&full, 2),
            "{what}: unpruned, the bodies add something"
        );
        for level in [3, 4] {
            same(
                &format!("{what}, level {level}"),
                &leaf_outputs(&mut op, level),
                &leaf_outputs(&mut full, level),
            );
        }
    }
}

/// Complex k (Helmholtz CH5.1a): under `HelmholtzDiagonal::Rule` the diagonal form takes a coarse
/// level unpruned; pruned, it takes no pruned level (no diagonal level, so no transfer functions or
/// signatures there) and keeps the unpruned levels' choice; the regimes are `Decaying` on the
/// pruned levels, `High` where the form takes a class, `Low` elsewhere. Yukawa: no level `High`.
#[test]
fn the_diagonal_form_and_the_regimes_on_pruned_levels() {
    // Re kD = 200, Im kD = 20: the damped bound sends level 2 to RCR (CH4.3a §5) and takes
    // levels 3 and 4.
    let k = Wavenumber::new(200.0, 20.0).unwrap();
    let degrees = [0, 0, 120, 70, 45, 30];
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let build = |pruned: usize| {
        HelmholtzOperator::<f64>::unbuilt(
            k,
            densities,
            &domain(),
            &degrees,
            false,
            8,
            DEFAULT_BLOCK_BUDGET,
        )
        .unwrap()
        .with_diagonal(HelmholtzDiagonal::Tolerance(1e-3))
        .with_pruned_levels(pruned)
        .build_tables()
    };
    let full = build(0);
    let taken: Vec<bool> = (0..degrees.len())
        .map(|l| full.diagonal_classes(l).is_some())
        .collect();
    assert!(
        taken[3] && taken[4],
        "unpruned, the form takes levels 3 and 4: {taken:?}"
    );
    assert_eq!(
        full.regimes(),
        (0..degrees.len())
            .map(|l| if taken[l] { Regime::High } else { Regime::Low })
            .collect::<Vec<_>>()
    );
    let op = build(4);
    for (l, &unpruned) in taken.iter().enumerate() {
        assert_eq!(
            op.diagonal_classes(l).is_some(),
            l >= 4 && unpruned,
            "level {l}: the form on a pruned level, or a choice changed"
        );
    }
    let want: Vec<Regime> = (0..degrees.len())
        .map(|l| match l {
            _ if l < 4 => Regime::Decaying,
            _ if taken[l] => Regime::High,
            _ => Regime::Low,
        })
        .collect();
    assert_eq!(op.regimes(), want);
    // Yukawa takes no diagonal level: Decaying or Low.
    let yukawa_k = yukawa(100.0);
    let op = HelmholtzOperator::<f64>::unbuilt(
        yukawa_k,
        Densities::new(yukawa_k.kind(), ChargeKind::Real, 1),
        &domain(),
        &[0, 0, 6, 6, 5, 4],
        false,
        8,
        DEFAULT_BLOCK_BUDGET,
    )
    .unwrap()
    .with_diagonal(HelmholtzDiagonal::Tolerance(1e-3))
    .with_pruned_levels(3)
    .build_tables();
    assert_eq!(
        op.regimes(),
        [
            Regime::Decaying,
            Regime::Decaying,
            Regime::Decaying,
            Regime::Low,
            Regime::Low,
            Regime::Low
        ]
    );
}
