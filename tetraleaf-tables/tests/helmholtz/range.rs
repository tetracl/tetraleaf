//! The f64 range of the RCR tables (Helmholtz CH2.3b; review 2026-11-19, M13;
//! `tetraleaf_tables::helmholtz::range`): at the largest degree each predicate admits the tables
//! build and apply finite, one degree above it the build panics (the translations' factor on
//! `Shift::new`'s finiteness assert, the M2L on its start column or an entry); `check` names the first level out of range, keeps to its level
//! mask, and passes every case of CH2.1b's matrix on a tree of the octree's full depth.
//!
//! Measure: finiteness of every output value of an application to a deterministic input (every
//! coefficient of a table meets some input value, so a non-finite coefficient makes a
//! non-finite output, an infinite one against a zero input a NaN).

use std::panic::{AssertUnwindSafe, catch_unwind};

use tetraleaf_math::{Complex, Layout};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::HelmholtzTables;
use tetraleaf_tables::helmholtz::range::{
    RangeError, RangeLimit, check, m2l_in_range, m2l_limit, translation_limit,
    translations_in_range,
};

use super::input;

/// The tables of `degrees` at k̂₀, no stored M2L blocks (formed per call, the same values).
fn tables(k_root: Complex<f64>, degrees: &[usize]) -> HelmholtzTables<f64> {
    HelmholtzTables::build(k_root, degrees, 0)
}

/// The planes of a multipole on these tables: one for Yukawa and real shifts, else two.
fn planes(tables: &HelmholtzTables<f64>) -> usize {
    if tables.real_shifts() { 1 } else { 2 }
}

fn finite(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite())
}

/// M2M from every octant into level 0 and L2L from level 0 into every octant, at the
/// degrees of `tables` (two levels): whether every output is finite.
fn translations_finite(tables: &HelmholtzTables<f64>) -> bool {
    let planes = planes(tables);
    let (q, p) = (tables.m2l_degree(0), tables.m2l_degree(1));
    let mut scratch = tables.scratch();
    (0..OCTANT_COUNT).all(|o| {
        let child = input(p, planes, o as u64);
        let mut parent = vec![0.0; planes * Layout::new(q).len()];
        tables.m2m(0, o, &child, &mut parent, planes, 1, &mut scratch);
        let local = input(q, planes, 100 + o as u64);
        let mut into = vec![0.0; planes * Layout::new(p).len()];
        tables.l2l(1, o, &local, &mut into, planes, 1, &mut scratch);
        finite(&parent) && finite(&into)
    })
}

/// M2L on level 2 at one offset of each distance: whether every output is finite.
fn m2l_finite(tables: &HelmholtzTables<f64>) -> bool {
    let planes = if tables.is_yukawa() { 1 } else { 2 };
    let q = tables.m2l_degree(2);
    let mut scratch = tables.scratch();
    let mut seen = Vec::new();
    (0..M2L_OFFSET_COUNT).all(|d| {
        let squared: i64 = m2l_offsets()[d].iter().map(|x| x * x).sum();
        if seen.contains(&squared) {
            return true;
        }
        seen.push(squared);
        let multipole = input(q, planes, d as u64);
        let mut local = vec![0.0; tables.local_planes() * Layout::new(q).len()];
        tables.m2l(2, d, &multipole, planes, &mut local, 1, &mut scratch);
        finite(&local)
    })
}

#[test]
fn the_translations_at_their_limit() {
    // s_P = |k̂₀| √3 on level 0: 10⁻⁶ and 10⁻¹², Yukawa, real and complex k.
    let root = 3.0_f64.sqrt();
    for (scale, direction) in [
        (1e-6, Complex::new(0.0, 1.0)),
        (1e-12, Complex::new(0.0, 1.0)),
        (1e-6, Complex::new(1.0, 0.0)),
        (1e-9, Complex::new(0.6, 0.8)),
    ] {
        let k_root = direction * (scale / root);
        let child = k_root * 0.5;
        let limit = translation_limit(child, 10_000).expect("a limit below 10,000");
        println!("s_P = {scale:e}, k̂₀ = {k_root}: q ≤ {limit}");
        // q log₁₀(1/s_P) ≲ 308.
        let expected = 308.25 / scale.log10().abs();
        assert!(
            (limit as f64 - expected).abs() <= 1.5,
            "{limit} against {expected:.1}"
        );
        assert!(translations_in_range(child, limit));
        assert!(!translations_in_range(child, limit + 1));
        assert!(translations_finite(&tables(k_root, &[limit, 3])));
        // One above it a coefficient is not finite, which the build's own assert refuses.
        let build = catch_unwind(AssertUnwindSafe(|| tables(k_root, &[limit + 1, 3])));
        assert!(
            build.is_err(),
            "s_P = {scale:e}: degree {} builds",
            limit + 1
        );
    }
    // At s_P = 1 the factor is at most 1: no limit.
    let k_root = Complex::new(0.0, 1.0);
    assert!(translations_in_range(k_root * 0.5, 100_000));
    assert_eq!(translation_limit(k_root * 0.5, 0), None);
}

#[test]
fn the_m2l_at_its_limit() {
    // k̂ on level 2: Yukawa and real k below s = 1, and complex k at s = 1.
    for k_level in [
        Complex::new(0.0, 0.01),
        Complex::new(0.3, 0.0),
        Complex::new(3.0, 0.5),
    ] {
        let k_root = k_level * 4.0;
        let limit = m2l_limit(k_level, 400).expect("a limit below 400");
        println!("k̂₂ = {k_level}: q ≤ {limit}");
        assert!((80..200).contains(&limit), "{limit}");
        assert!(m2l_in_range(k_level, limit));
        assert!(!m2l_in_range(k_level, limit + 1));
        assert!(m2l_finite(&tables(k_root, &[0, 0, limit])));
        let build = catch_unwind(AssertUnwindSafe(|| tables(k_root, &[0, 0, limit + 1])));
        assert!(
            build.is_err(),
            "k̂₂ = {k_level}: degree {} builds",
            limit + 1
        );
    }
}

#[test]
fn the_check_names_the_first_level_out_of_range() {
    let k_root = Complex::new(0.0, 0.04);
    // Level 2's M2L at degree 100 (2q = 200, beyond the start column), refused unless the mask
    // leaves it out; its translations are not checked (the finest level).
    let degrees = [0, 0, 100];
    let error = check(k_root, &degrees, &[true; 3]).unwrap_err();
    assert_eq!(
        error,
        RangeError {
            level: 2,
            limit: RangeLimit::M2l,
            degree: 100,
            max_degree: m2l_limit(k_root * 0.25, 100),
        }
    );
    println!("{error}");
    assert!(check(k_root, &degrees, &[true, true, false]).is_ok());
    // A deep tree at κ̂₀ = 10⁻⁸: the first level whose translations overflow, before any M2L.
    let k_root = Complex::new(0.0, 1e-8);
    let mut degrees = vec![30; 17];
    degrees[0] = 0;
    degrees[1] = 0;
    let error = check(k_root, &degrees, &[true; 17]).unwrap_err();
    assert_eq!(error.limit, RangeLimit::Translations);
    let child = k_root * 0.5f64.powi(error.level as i32 + 1);
    assert_eq!(error.max_degree, translation_limit(child, 30));
    assert!(error.max_degree.unwrap() < 30);
    // Every level above it passes.
    let above: Vec<usize> = degrees[..=error.level].to_vec();
    assert!(check(k_root, &above[..error.level], &vec![true; error.level]).is_ok());
    println!("{error}");
}

#[test]
fn every_case_of_ch2_1b_s_matrix_is_in_range() {
    // Yukawa at κD = 10⁻² to 10³ (k̂₀ = iκD/2 on the root of half-width D/2), the plateau's
    // degrees at 10⁻³, 10⁻⁶ and 10⁻⁸ on every level from 2 (0 on levels 0 and 1), on a tree of
    // the octree's deepest level 16: every level's translations and M2L in range.
    for kd in [1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0] {
        for p in [7, 15, 24] {
            let degrees: Vec<usize> = (0..17).map(|l| if l < 2 { 0 } else { p }).collect();
            let k_root = Complex::new(0.0, kd / 2.0);
            assert_eq!(
                check(k_root, &degrees, &[true; 17]),
                Ok(()),
                "κD = {kd}, p = {p}"
            );
        }
    }
}

#[test]
fn f32_tables_refuse_their_own_overflow() {
    // f32 tables are the f64 tables rounded (f32's range is CH7.1's): on level 2 at κ̂ = 0.01
    // the rounded M2L coefficients overflow f32 from q = 18 (2q = 36), far inside f64's range,
    // and the build refuses them as it refuses f64's.
    let k_root = Complex::new(0.0, 0.04);
    assert!(m2l_in_range(k_root * 0.25, 18));
    HelmholtzTables::<f32>::build(k_root, &[0, 0, 17], 0);
    let build = catch_unwind(|| HelmholtzTables::<f32>::build(k_root, &[0, 0, 18], 0));
    let message = build.unwrap_err();
    let message = message.downcast_ref::<String>().expect("a formatted panic");
    assert!(
        message.contains("not finite in the tables' precision"),
        "{message}"
    );
}
