//! M1 A1. Independent references for the cube and sphere of check_level_counts.

use super::*;
use tetraleaf_exec::helmholtz::LevelWork;
use tetraleaf_octree::{constants::DEEPEST_LEVEL, morton};

// CHA.7d1. On the single-rank build every point is local. Assign the input
// coordinates to leaves afresh, independently of redistribution and exchange.
fn plan_counts(fmm: &HelmholtzFmm<'_, f64>, inputs: &Inputs) -> Vec<u64> {
    let plan = fmm.plan();
    let index = plan.index();
    let population = |points: &[[f64; 3]]| {
        let mut n = vec![0u64; index.leaves().len()];
        for &point in points {
            let key = morton::from_physical_point(
                point,
                &fmm.domain().physical_box(),
                DEEPEST_LEVEL as usize,
            );
            n[index.local_leaf_containing(key).unwrap() as usize] += 1;
        }
        n
    };
    let sources = population(&inputs.sources);
    let targets = population(&inputs.targets);
    let points = |entries: &[u32]| entries.iter().map(|&j| sources[j as usize]).sum::<u64>();
    let mut rows = Vec::new();
    for (l, lists) in plan.levels().iter().enumerate() {
        let mut target = [0; 3];
        for (r, j) in index.leaves().local(l).enumerate() {
            target[0] += targets[j] * lists.l2p().row(r).len() as u64;
            target[1] += targets[j] * lists.w().row(r).len() as u64;
            target[2] += targets[j] * points(lists.near().row(r));
        }
        // OperatorKind::ALL, then nonempty V rows.
        rows.extend([
            points(lists.p2m().entries()),
            (lists.m2m_local().len() + lists.m2m_global().len()) as u64,
            lists.v().len() as u64,
            points(lists.x().entries()),
            lists.l2l().len() as u64,
        ]);
        rows.extend(target);
        rows.push(
            lists
                .v()
                .row_offsets()
                .windows(2)
                .filter(|w| w[0] != w[1])
                .count() as u64,
        );
    }
    rows
}

// CHA.7d2 §1, CHA.7d3 §§1, 2.1. AVX-512, gradients, ns. These small
// problems stay below the translation knees and the diagonal step.
fn hand_prices(work: &[LevelWork], l: usize) -> [f64; 10] {
    let level = work[l];
    let q = (level.degree + 1) as f64;
    let t = level.translation;
    let translation = |other: usize, up| {
        let big = (t.max(other) + 1) as f64;
        let small = (t.min(other) + 1) as f64;
        let cube = big.powi(3);
        assert!(big <= 118.);
        match (up, t.max(other), t.min(other)) {
            (true, 0, _) => 430.381,
            (false, 0, _) => 5349.34,
            (true, _, 0) => 2.29667 * cube,
            (false, _, 0) => 2.35535 * cube,
            (true, _, _) => 2980.3 + 2.46224 * cube + 5.86414 * small * small * small,
            (false, _, _) => 6504.48 + 3.8649 * cube,
        }
    };
    let rcr = 2.33921 * q * q * q;
    let (pair, per_box, call) = match level.m2l {
        LevelM2l::Rotation => (rcr, 0., 0.),
        LevelM2l::Batched => (1.15969 * q.powi(4), 0., 567.077 * q.powi(4)),
        LevelM2l::Dense => (
            (6.0531 + if q >= 18. { 0.588415 } else { 0. }) * q.powi(4),
            0.,
            0.,
        ),
        LevelM2l::PlaneWave { waves } => (0., waves as f64 * (3.51456 * q * q), 0.),
        LevelM2l::Diagonal { share } => {
            assert!(q < 90.);
            let diagonal = q * q * (9.84833 + 0.535735 * q);
            (
                share * diagonal + (1. - share) * rcr,
                q * q * (916.062 + 1.73412 * q),
                0.,
            )
        }
    };
    let mut prices = [
        247.852 + 1.92976 * q * q,
        translation(work.get(l + 1).map_or(t, |next| next.translation), true),
        pair,
        339. + 7.85 * q * q,
        if l == 0 {
            0.
        } else {
            translation(work[l - 1].translation, false)
        },
        322.187 + 4.39448 * q * q,
        274. + 26.4 * q * q,
        4.58016,
        per_box,
        call,
    ];
    for (i, price) in prices.iter_mut().enumerate() {
        if level.skipped[if i < 8 { i } else { OperatorKind::M2l as usize }] {
            *price = 0.;
        }
    }
    prices
}

pub(super) fn check(
    fmm: &HelmholtzFmm<'_, f64>,
    inputs: &Inputs,
    key: &str,
    comm: &SimpleCommunicator,
) {
    let report = fmm.report();
    let work = report.operator().planned_level_work(false);
    let mut counts = Vec::new();
    for row in report.level_counts() {
        counts.extend(row.kinds.to_array());
        counts.push(row.v_boxes);
    }
    let mut prices = Vec::new();
    for row in report.level_costs(&HELMHOLTZ_COSTS_X86) {
        prices.extend(row.alpha.map(f64::to_bits));
        prices.extend([row.m2l_box.to_bits(), row.m2l_call.to_bits()]);
    }
    let plan = plan_counts(fmm, inputs);
    let hand: Vec<_> = (0..work.len())
        .flat_map(|l| hand_prices(&work, l).map(f64::to_bits))
        .collect();
    for (name, expected, actual) in [("counts", &plan, &counts), ("prices", &hand, &prices)] {
        assert!(
            everywhere(!expected.is_empty() && expected == actual, comm),
            "{key} {name}: expected {expected:?}, got {actual:?}"
        );
    }
    // Also export the exact words for the validation harness at one rank.
    if comm.size() == 1
        && let Some(dir) = std::env::var_os("M1_RESULTS")
    {
        for (side, words) in [
            ("plan", plan),
            ("report", counts),
            ("hand-prices", hand),
            ("level-costs", prices),
        ] {
            let bytes: Vec<_> = words.into_iter().flat_map(u64::to_le_bytes).collect();
            std::fs::write(
                std::path::Path::new(&dir).join(format!("{key}.{side}")),
                bytes,
            )
            .unwrap();
        }
    }
}
