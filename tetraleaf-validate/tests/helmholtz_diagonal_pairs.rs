//! The pair study of the diagonal form's damping factor (Helmholtz CH5.1c1,
//! `tetraleaf_validate::helmholtz_diagonal_pairs`; docs/helmholtz/tasks/CH5.1c1.md). No MPI.
//!
//! Error measures: the factor's arithmetic against ref's `bound` to 10⁻¹⁰ relative (the exponent e^x rounds),
//! and the Hankel term without the factor against its direct maximum by `tetraleaf_math::radial::hankel_h` to
//! 10⁻¹⁰ relative; the harness
//! against CH4.3a's pair study: per pair within 2E of S6's factor (the larger of the relative ℓ2
//! errors of φ̃ and ∇φ̃ against RCR, `PairRow::per_pair`); the input-relative error of real k equal
//! to the per-pair one up to the ratio of RCR's field to the direct sum's (within 10 %).

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::rules::{DEFAULT_PRUNING_THRESHOLD, pruned_levels};
use tetraleaf_exec::helmholtz::{DegreeRule, TransferBuild, Wavenumber};
use tetraleaf_math::Complex;
use tetraleaf_math::radial::hankel_h;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::diagonal::{BoundConstants, bound, classes};
use tetraleaf_validate::helmholtz_diagonal_pairs::{
    CORNER_REACH, Origin, PairRow, Placement, Set, Unit, bound_damped, least_radii_exponent,
    measure, pruned, s6_units, undamped_term, units, w1_units,
};

/// C_T u |z| max_{j ≤ 2p} (2j + 1)|h_j(z)| directly: the Hankel term of the bound without its damping
/// factor (CH4.3a's E′ − C₀ u), by `hankel_h` (scaled by e^{Im z}, undone here).
fn direct_term(z: Complex<f64>, p: usize, c_t: f64, u: f64) -> f64 {
    let mut h = vec![Complex::new(0.0, 0.0); 2 * p + 1];
    hankel_h(z, 1.0, &mut h, None);
    let undo = (-z.im).exp();
    let max = h
        .iter()
        .enumerate()
        .map(|(j, v)| (2 * j + 1) as f64 * v.norm() * undo)
        .fold(0.0, f64::max);
    c_t * u * z.norm() * max
}

/// The factor's arithmetic: E_d at (1, 1) is ref's bound, at (0, 0) E′ (its Hankel term against the
/// direct maximum); the least exponent makes the measured value 2 E_d where it binds.
#[test]
fn the_factor_arithmetic() {
    let constants = BoundConstants::F64_INTERPOLATED;
    let floor = constants.c_0 * constants.unit_roundoff;
    let a = 3f64.sqrt();
    for &(ka, eta, p) in &[(8.0, 0.1, 16), (5.4, 1.0, 15), (27.0, 0.1, 41)] {
        let unit = Unit { ka, eta, p };
        let k = unit.k_hat();
        for class in classes() {
            let o = class.representative;
            let t = 2.0 * f64::from(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]).sqrt();
            let e = bound(k, t, a, p, constants);
            let (x_t, x_a) = (k.im * t, k.im * 2.0 * a);
            let tau = undamped_term(e, floor, x_t + x_a);
            let e_u = tau + floor;
            assert!(tau > 0.0 && tau.is_finite());
            let direct = direct_term(k * t, p, constants.c_t, constants.unit_roundoff);
            assert!((tau / direct - 1.0).abs() < 1e-10, "{tau} {direct}");
            let row = PairRow {
                class: 0,
                distance: t,
                term: tau,
                floor,
                x_distance: x_t,
                x_radii: x_a,
                per_pair: 0.0,
                input: 0.0,
                extended: false,
            };
            assert!(
                (row.bound(1.0, 1.0) / e - 1.0).abs() < 1e-10,
                "{e} {}",
                row.bound(1.0, 1.0)
            );
            assert_eq!(row.bound(0.0, 0.0), e_u);
            assert!(row.bound(0.5, 0.5) <= e && row.bound(0.5, 0.5) >= e_u);
            // Binding: measured = 2 E_d at the least exponent.
            let measured = 10.0 * e_u;
            let y = least_radii_exponent(measured, tau, floor, 0.3 * x_t, x_a);
            let at = bound_damped(tau, floor, 0.3 * x_t + y * x_a);
            assert!((2.0 * at / measured - 1.0).abs() < 1e-10, "{at} {measured}");
            // Below twice the floor nothing binds.
            assert_eq!(
                least_radii_exponent(1.5 * floor, tau, floor, x_t, x_a),
                f64::NEG_INFINITY
            );
        }
    }
    // Real k: no exponent can lower or raise the bound.
    assert_eq!(
        least_radii_exponent(1e-6, 1e-8 - 2e-14, 2e-14, 0.0, 0.0),
        f64::INFINITY
    );
    assert_eq!(
        least_radii_exponent(1e-9, 1e-8 - 2e-14, 2e-14, 0.0, 0.0),
        f64::NEG_INFINITY
    );
}

/// The pruning test against exec's `pruned_levels` on the unit cube at several levels and leaves
/// one level below, and the units' degrees against the rule.
#[test]
fn the_units() {
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    for &(re, im) in &[(100.0, 10.0), (300.0, 300.0), (30.0, 100.0), (500.0, 1.0)] {
        let k = Wavenumber::new(re, im).unwrap();
        for level in 2..7 {
            let w = 1.0 / f64::from(1u32 << level);
            for &eps in &[1e-3, 1e-8] {
                let exec =
                    pruned_levels(&k, &domain, eps, DEFAULT_PRUNING_THRESHOLD, level + 1) > level;
                assert_eq!(pruned(im * w, eps), exec, "{re} {im} l{level} {eps:e}");
            }
        }
    }
    assert!(!pruned(0.0, 1e-3));

    let s6 = s6_units();
    assert_eq!(s6, s6_units(), "deterministic");
    let rule = DegreeRule::CALIBRATED;
    for (unit, origin) in &s6 {
        let Origin::S6 { epsilon, factor } = *origin else {
            panic!("an S6 origin")
        };
        assert_eq!(unit.p, rule.degree(unit.ka, epsilon / factor));
        assert!(!pruned(unit.eta * unit.ka * 2.0 / 3f64.sqrt(), epsilon));
        assert!(unit.ka <= 128.0 + 1e-9 && unit.ka > 2.8);
    }
    let w1 = w1_units();
    let a0 = 3f64.sqrt() / 2.0;
    for (unit, origin) in &w1 {
        let Origin::W1 {
            re_kd,
            im_kd,
            level,
            epsilon,
        } = *origin
        else {
            panic!("a W1 origin")
        };
        let a = 3f64.sqrt() / f64::from(1u32 << (level + 1));
        let k = Wavenumber::new(re_kd, im_kd).unwrap();
        assert_eq!(unit.p, DegreeRule::CH5_1B.degree_for(&k, a, a0, epsilon));
        assert!((unit.ka - re_kd * a).abs() < 1e-12 && unit.ka >= 1.35);
        assert!(pruned_levels(&k, &domain, epsilon, DEFAULT_PRUNING_THRESHOLD, level + 1) <= level);
    }
    // CH5.1b's term raises the degrees of complex k: some W1 unit lies above Re(k) a's degree.
    assert!(w1.iter().any(|(u, o)| u.p > rule.degree(u.ka, o.epsilon())));
    let merged = units(&[Set::S6, Set::W1]);
    let origins: usize = merged.iter().map(|(_, o)| o.len()).sum();
    assert_eq!(origins, s6.len() + w1.len());
    for (i, (u, _)) in merged.iter().enumerate() {
        assert!(!merged[i + 1..].iter().any(|(v, _)| v == u), "{u:?} twice");
    }
}

/// `Far`'s points lie in their boxes, near the farthest corners; `Uniform`'s in their boxes.
#[test]
fn the_placements() {
    let reach = 2.0 * CORNER_REACH;
    for class in classes() {
        let t = class.representative.map(|x| 2.0 * f64::from(x));
        let (s, x) = Placement::Far.points(t, 7);
        for y in &s {
            for i in 0..3 {
                assert!(y[i].abs() <= 1.0 && y[i].abs() >= 1.0 - reach, "{y:?}");
                // Away from t.
                assert!(y[i] * if t[i] > 0.0 { -1.0 } else { 1.0 } > 0.0);
            }
        }
        for z in &x {
            for i in 0..3 {
                let d = z[i] - t[i];
                assert!(d.abs() <= 1.0 && d.abs() >= 1.0 - reach, "{z:?} {t:?}");
                assert!(d * if t[i] > 0.0 { 1.0 } else { -1.0 } > 0.0);
            }
        }
        let (s, x) = Placement::Uniform.points(t, 7);
        assert!(s.iter().all(|y| y.iter().all(|v| v.abs() <= 1.0)));
        assert!(
            x.iter()
                .all(|z| z.iter().zip(&t).all(|(v, c)| (v - c).abs() <= 1.0))
        );
    }
}

/// The harness against CH4.3a's pair study: every class within 2E per pair under S6's factor for
/// damped k at k a = 8 (η = 0.1, p = 16, both builds and placements), and for real k the
/// input-relative error the per-pair one's order (the undamped field is the field, up to RCR's
/// truncation).
#[test]
fn the_harness_against_ch4_3a() {
    let builds = [TransferBuild::Direct, TransferBuild::Interpolated];
    let placements = [Placement::Uniform, Placement::Far];
    let damped = Unit {
        ka: 8.0,
        eta: 0.1,
        p: 16,
    };
    let rows = measure(damped, &builds, &placements, 11);
    assert_eq!(rows.len(), 2 * 2 * 34);
    for (build, placement, row) in &rows {
        let e = row.bound(1.0, 1.0);
        assert!(row.per_pair.is_finite() && row.input.is_finite());
        assert!(
            row.per_pair <= 2.0 * e,
            "{build:?} {placement:?} class {}: {} > 2E = {}",
            row.class,
            row.per_pair,
            2.0 * e
        );
        // Damped: the input-relative error lies below the per-pair one (the field decays).
        assert!(row.input <= row.per_pair, "{row:?}");
    }
    let real = Unit {
        ka: 8.0,
        eta: 0.0,
        p: 16,
    };
    for (_, _, row) in measure(real, &builds[1..], &placements[..1], 11) {
        assert!(row.per_pair <= 2.0 * row.bound(1.0, 1.0));
        // Real k: no exponent, so every form is the same bound, S6's real-k E.
        assert_eq!((row.x_distance, row.x_radii), (0.0, 0.0));
        assert_eq!(row.bound(0.0, 0.0), row.bound(1.0, 1.0));
        assert_eq!(row.bound(0.3, 2.0), row.bound(1.0, 1.0));
        let ratio = row.input / row.per_pair;
        assert!(row.extended || (0.9..1.1).contains(&ratio), "{row:?}");
    }
}
