//! The f64 range of the RCR tables in the operator (Helmholtz CH2.3b; review 2026-11-19, M13):
//! `HelmholtzOperator::check_range` and `with_block_budget` refuse each limit of
//! `tetraleaf_tables::helmholtz::range` with `OperatorError::Range` naming the first level out of
//! range, before any table is built, and build at the largest degree in range; pruned levels and
//! levels with waves leave the M2L check; a setter that rebuilds past the range panics.

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::{
    ChargeKind, Densities, HelmholtzM2l, HelmholtzOperator, OperatorError, PlaneWavePrecision,
    RangeError, RangeLimit, Unbuilt, Wavenumber,
};
use tetraleaf_octree::PhysicalBox;
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::range::{Width, m2l_limit, translation_limit};

/// The unit cube: level l has half-width 2^{−(l+1)}.
fn domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
}

fn unbuilt(k: Wavenumber, degrees: &[usize]) -> HelmholtzOperator<f64, Unbuilt> {
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    HelmholtzOperator::<f64>::unbuilt(k, densities, &domain(), degrees, false, 8, 0).unwrap()
}

fn built(k: Wavenumber, degrees: &[usize]) -> Result<HelmholtzOperator<f64>, OperatorError> {
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    HelmholtzOperator::<f64>::with_block_budget(k, densities, &domain(), degrees, false, 8, 0)
}

fn range_error(result: Result<impl Sized, OperatorError>) -> RangeError {
    match result {
        Err(OperatorError::Range(error)) => error,
        Err(other) => panic!("another error: {other}"),
        Ok(_) => panic!("built past the range"),
    }
}

#[test]
fn the_m2l_limit_is_refused_before_the_tables() {
    // Yukawa at κD = 0.08 and real k at kD = 2.4: k̂₂ = 0.01i and 0.3 on level 2 (s < 1).
    for k in [
        Wavenumber::new(0.0, 0.08).unwrap(),
        Wavenumber::new(2.4, 0.0).unwrap(),
    ] {
        let k_hat = unbuilt(k, &[0, 0, 0]).tables().k_hat(2);
        let limit = m2l_limit(k_hat, 400).unwrap();
        let degrees = [0, 0, limit + 1];
        let error = range_error(built(k, &degrees));
        assert_eq!(
            error,
            RangeError {
                level: 2,
                limit: RangeLimit::M2l,
                degree: limit + 1,
                max_degree: Some(limit),
                width: Width::F64,
            },
            "{k:?}"
        );
        assert!(unbuilt(k, &degrees).check_range().is_err());
        let op = built(k, &[0, 0, limit]).unwrap();
        assert!(op.tables().has_m2l(2));
        println!("{k:?}: {error}");
    }
}

#[test]
fn the_translation_limit_is_refused_before_the_tables() {
    // Yukawa at κD = 10⁻⁸: level 3's s_P ≈ 1.1 · 10⁻⁹, so its translations to level 4 stop near
    // q = 34, below its M2L's limit; levels 2 and 4 stay low.
    let k = Wavenumber::new(0.0, 1e-8).unwrap();
    let k_hat = unbuilt(k, &[0; 5]).tables().k_hat(4);
    let limit = translation_limit(k_hat, 1000).unwrap();
    let error = range_error(built(k, &[0, 0, 6, limit + 1, 6]));
    assert_eq!(
        error,
        RangeError {
            level: 3,
            limit: RangeLimit::Translations,
            degree: limit + 1,
            max_degree: Some(limit),
            width: Width::F64,
        }
    );
    // The finest level has no translations to check.
    assert!(built(k, &[0, 0, 6, limit, 6]).is_ok());
    assert!(built(k, &[0, 0, 6, 6, limit + 1]).is_ok());
    println!("{error}");
}

#[test]
fn pruned_levels_and_levels_with_waves_leave_the_m2l_check() {
    // Level 2's M2L at degree 120 (2q = 240, beyond the start column at every distance).
    let degrees = [0, 0, 120];
    let yukawa = Wavenumber::new(0.0, 0.08).unwrap();
    assert!(unbuilt(yukawa, &degrees).check_range().is_err());
    // Pruned: no M2L there, nothing to refuse; the tables build.
    let op = unbuilt(yukawa, &degrees).with_pruned_levels(3);
    assert!(op.check_range().is_ok());
    let op = op.build_tables();
    assert!(!op.tables().has_m2l(2));
    // The exponential M2L on level 2: no coaxial M2L table there.
    let real = Wavenumber::new(2.4, 0.0).unwrap();
    assert!(unbuilt(real, &degrees).check_range().is_err());
    let waves = unbuilt(real, &degrees)
        .with_m2l(HelmholtzM2l::PlaneWave, 0)
        .with_plane_wave_precision(PlaneWavePrecision::PerLevel(vec![
            None,
            None,
            Some(Precision::Iprec2),
        ]));
    assert_eq!(waves.check_range(), Ok(()));
}

#[test]
#[should_panic(expected = "level 2's M2L tables leave f64's range at degree 120")]
fn a_setter_rebuilding_past_the_range_panics() {
    let op = unbuilt(Wavenumber::new(0.0, 0.08).unwrap(), &[0, 0, 120])
        .with_pruned_levels(3)
        .build_tables();
    // Unpruned, level 2 needs its M2L tables at degree 120.
    let _ = op.with_pruned_levels(0);
}

#[test]
fn the_block_budget_changes_nothing() {
    // The range does not read the block budget.
    let k = Wavenumber::new(0.0, 0.08).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let error = HelmholtzOperator::<f64>::with_block_budget(
        k,
        densities,
        &domain(),
        &[0, 0, 120],
        false,
        8,
        DEFAULT_BLOCK_BUDGET,
    );
    assert!(matches!(error, Err(OperatorError::Range(_))));
}
