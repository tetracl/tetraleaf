//! The acceptance tests of CH0.8b, the final pass (docs/helmholtz/tasks/CH0.8b.md, "Tests that
//! prove it"). `final_pass` owns the one MPI initialisation of this executable; one rank. Run it
//! with `cargo test -p tetraleaf-spike-census --release --test final_pass` (on macOS with
//! `HWLOC_COMPONENTS=-darwin`).

use mpi::traits::Communicator;
use tetraleaf_exec::cost::M2lUnit;
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::{DegreeRule, LevelM2l, Regime};
use tetraleaf_spike_census::census::Census;
use tetraleaf_spike_census::library::{self, LibraryCensus, Settings};
use tetraleaf_spike_census::model::rcr_cost;
use tetraleaf_spike_census::tree::{fine_keys, octree_with_width, width_level};
use tetraleaf_spike_census::workloads::Workload;
use tetraleaf_tables::helmholtz::plane_wave::merge::plane_wave_degree;
use tetraleaf_validate::fmm_accuracy::Distribution;

/// The first pass's tree: c_leaf = 1, 128 points per leaf, the root cube, no near rules.
fn first_pass_settings() -> Settings {
    Settings {
        c_leaf: Some(1.0),
        max_points_per_leaf: Some(128),
        domain: Some([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        near_rules_off: true,
        threads: 4,
        ..Settings::default()
    }
}

/// Test 1: the library's tree at the first pass's settings, counted by the first pass's census
/// on the library's plan, against the first pass's census of its own tree.
fn the_two_passes_on_one_tree<C: mpi::traits::CommunicatorCollectives>(comm: &C) {
    for (workload, kd) in [
        (Workload::W1, 50.0),
        (Workload::W1, 100.0),
        (Workload::w3_resolved(20.0), 20.0),
    ] {
        let points = workload.points(kd);
        let keys = fine_keys(&points);
        let tree = octree_with_width(&keys, 128, width_level(Some(1.0), kd), comm);
        let first = Census::new(&tree, &keys);
        let ours =
            library::census(&points, kd, 1e-6, first_pass_settings(), comm).expect("the build");
        let name = format!("{} at kD = {kd}", workload.name());
        assert_eq!(ours.side, 1.0, "{name}: the root cube");
        assert_eq!(
            first.levels.len(),
            ours.levels.len(),
            "{name}: the levels of the two trees"
        );
        for (a, b) in first.levels.iter().zip(&ours.levels) {
            let l = a.level;
            let c = &b.census;
            assert_eq!(a.occupied, c.occupied, "{name}, level {l}: occupied boxes");
            assert_eq!(
                (a.occupied_leaves, a.leaf_points, a.max_leaf_points),
                (c.occupied_leaves, c.leaf_points, c.max_leaf_points),
                "{name}, level {l}: occupied leaves and their points"
            );
            assert_eq!(a.v_by_class, c.v_by_class, "{name}, level {l}: V by class");
            assert_eq!(a.p2p_pairs, c.p2p_pairs, "{name}, level {l}: P2P pairs");
            assert_eq!(
                (a.w_points, a.x_points),
                (c.w_points, c.x_points),
                "{name}, level {l}: W and X points"
            );
        }
        println!(
            "test 1: {name}: {} levels, {} occupied leaves, equal",
            ours.levels.len(),
            ours.levels
                .iter()
                .map(|l| l.census.occupied_leaves)
                .sum::<u64>()
        );
    }
}

/// Test 2: the first pass's counts of the library's plan against the library's own counts, and
/// the degrees against the calibrated rule.
fn the_census_agrees_with_the_library(c: &LibraryCensus, name: &str) -> usize {
    let mut raised_off_waves = 0;
    for l in &c.levels {
        let level = l.level;
        // The library counts every row of its plan; the census the occupied boxes. With the
        // empty-box rule the plan's rows hold no empty box, so the two agree.
        assert_eq!(
            l.census.v_pairs(),
            l.counts.m2l(M2lUnit::Pairs),
            "{name}, level {level}: V pairs"
        );
        assert_eq!(
            l.census.p2p_pairs,
            l.counts.kinds.get(OperatorKind::P2p),
            "{name}, level {level}: P2P pairs"
        );
        assert_eq!(
            l.memory.multipoles,
            l.memory.held * l.memory.multipole_size,
            "{name}, level {level}: multipole store"
        );
        if level >= 2 && l.memory.multipole_size > 0 {
            let complex = (l.degree + 1) * (l.degree + 1);
            assert_eq!(
                l.memory.multipole_size % (2 * complex),
                0,
                "{name}, level {level}: a multipole is (p + 1)² complex values per plane"
            );
        }
        if level >= 2 {
            assert_eq!(
                l.calibrated_degree,
                DegreeRule::CALIBRATED.degree(l.ka, c.epsilon),
                "{name}, level {level}"
            );
            // Below 10⁻⁶ a level with waves, and one the time rule took from the waves (the
            // operator's `from_waves`, which then runs the diagonal form or RCR), runs the waves'
            // resolving degree p_w = max(p, d) (`plane_wave_degree`, Helmholtz CH6.1g); every
            // other level the calibrated degree.
            if l.degree != l.calibrated_degree {
                assert!(
                    c.epsilon < 1e-6,
                    "{name}, level {level}: no raise at 10⁻⁶ and above"
                );
                assert_eq!(
                    l.degree,
                    plane_wave_degree(l.calibrated_degree, c.epsilon),
                    "{name}, level {level}: a raise is to the waves' degree"
                );
                if !matches!(l.m2l, LevelM2l::PlaneWave { .. }) {
                    raised_off_waves += 1;
                }
            }
        }
    }
    println!(
        "test 2: {name}: counts, stores and degrees agree ({raised_off_waves} levels raised off the waves)"
    );
    raised_off_waves
}

/// Test 3: the signatures of the diagonal form's levels.
fn the_signatures(c: &LibraryCensus, name: &str) {
    let mut seen = 0;
    for l in c.levels.iter().filter(|l| l.regime == Regime::High) {
        let n_phi = l.n_phi.expect("a level with the form has signatures");
        let values = l.memory.signature_values.unwrap();
        assert_eq!(
            values,
            2 * (2 * l.degree + 1) * n_phi,
            "{name}, level {}: 2 (2p + 1) N_φ",
            l.level
        );
        assert!(n_phi >= 4 * (l.degree + 1) - 3, "N_φ ≥ 4P − 3");
        assert!(!l.diagonal_classes.is_empty());
        assert!(l.signature_sources > 0 && l.signature_targets > 0);
        assert!(l.diagonal_pairs > 0 && l.diagonal_pairs <= l.v_pairs());
        // The form's pair share from the library's shapes (`LevelM2l::Diagonal`) and the census's.
        if let LevelM2l::Diagonal { share } = l.m2l {
            let ours = l.diagonal_pairs as f64 / l.v_pairs() as f64;
            assert!(
                (share - ours).abs() < 1e-12,
                "{name}, level {}: share {share} against {ours}",
                l.level
            );
        } else {
            panic!("{name}, level {}: H without the form", l.level);
        }
        seen += 1;
    }
    assert!(seen > 0, "{name}: a level with the diagonal form");
    println!("test 3: {name}: {seen} levels with the form");
}

/// Test 4: §7's counts in the first pass's units.
fn the_units(c: &LibraryCensus, name: &str) {
    for l in &c.levels {
        let p = (l.degree + 1) as f64;
        assert_eq!(l.m2l_as_rcr(), l.v_pairs() as f64 * 2.0 * p * p * p);
        assert_eq!(rcr_cost(l.degree, l.degree), 2.0 * p * p * p);
        match l.n_phi {
            None => assert_eq!(l.m2l_hybrid(), None),
            Some(n_phi) => {
                let rcr = (l.v_pairs() - l.diagonal_pairs) as f64 * 2.0 * p * p * p;
                let pair = (2.0 * p - 1.0) * n_phi as f64;
                let conversion = 2.0 * p * p * p + (2.0 * p - 1.0).powi(2) * n_phi as f64;
                let want = rcr
                    + l.diagonal_pairs as f64 * pair
                    + (l.signature_sources + l.signature_targets) as f64 * conversion;
                assert_eq!(l.m2l_hybrid(), Some(want), "{name}, level {}", l.level);
            }
        }
    }
    println!("test 4: {name}: units");
}

#[test]
fn final_pass() {
    // The library's builder asks for `Funneled` (its pool's threads).
    let (universe, _) =
        mpi::initialize_with_threading(mpi::Threading::Funneled).expect("MPI initialises once");
    let comm = universe.world();
    assert_eq!(comm.size(), 1, "the census runs on one rank");

    the_two_passes_on_one_tree(&comm);

    let defaults = Settings {
        threads: 4,
        ..Settings::default()
    };
    // The defaults on a small surface and volume, and a case with the diagonal form.
    for (workload, kd, eps) in [
        (Workload::W1, 50.0, 1e-6),
        (Workload::W1, 100.0, 1e-8),
        (Workload::w3_resolved(20.0), 20.0, 1e-4),
    ] {
        let c = library::census(&workload.points(kd), kd, eps, defaults, &comm).expect("build");
        let name = format!("{} at kD = {kd}, {eps:e}", workload.name());
        the_census_agrees_with_the_library(&c, &name);
        the_units(&c, &name);
    }
    // A level the time rule took from the waves at 10⁻⁸: W4's clusters at kD = 100 run level 2
    // on the diagonal form at p_w = 32 against a calibrated 29 (the sweep, AVX-512 and NEON).
    let (workload, kd) = (
        Workload::W4 {
            distribution: Distribution::Clusters,
            n: 100_000,
        },
        100.0,
    );
    let c = library::census(&workload.points(kd), kd, 1e-8, defaults, &comm).expect("build");
    let name = format!("{} at kD = {kd}, 1e-8", workload.name());
    assert!(
        the_census_agrees_with_the_library(&c, &name) > 0,
        "{name}: a level raised off the waves"
    );
    let kd = 200.0;
    let c = library::census(&Workload::W1.points(kd), kd, 1e-6, defaults, &comm).expect("build");
    let name = "W1 at kD = 200, 1e-6";
    assert_eq!(the_census_agrees_with_the_library(&c, name), 0);
    the_signatures(&c, name);
    the_units(&c, name);
}
