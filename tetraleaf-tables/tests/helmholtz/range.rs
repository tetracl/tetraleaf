//! The f64 range of the RCR tables (Helmholtz CH2.3b; review 2026-11-19, M13;
//! `tetraleaf_tables::helmholtz::range`): at the largest degree each predicate admits the tables
//! build and apply finite, one degree above it the build panics (the translations' factor on
//! `Shift::new`'s finiteness assert, the M2L on its start column or an entry); `check` names the
//! first level out of range, keeps to its level mask, and passes every case of CH2.1b's matrix on
//! a tree of the octree's full depth.
//!
//! Measure: finiteness of every output value of an application to a deterministic input (every
//! coefficient of a table meets some input value, so a non-finite coefficient makes a
//! non-finite output, an infinite one against a zero input a NaN).

use std::panic::{AssertUnwindSafe, catch_unwind};
use tetraleaf_tables::helmholtz::TableChoice;
use tetraleaf_tables::parts::Serial;

use tetraleaf_math::{Complex, Layout};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::HelmholtzTables;
use tetraleaf_tables::helmholtz::range::{
    RangeError, RangeLimit, Width, check, check_for, check_for_masked, m2l_in_range,
    m2l_in_range_for, m2l_in_range_for_on, m2l_limit, translation_limit, translations_in_range,
    translations_in_range_for,
};
use tetraleaf_tables::parts::Parts;

use super::input;

/// The tables of `degrees` at k̂₀, no stored M2L blocks (formed per call, the same values).
fn tables(k_root: Complex<f64>, degrees: &[usize]) -> HelmholtzTables<f64> {
    HelmholtzTables::build(k_root, degrees, &TableChoice::new(0), &Serial, None)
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
            width: Width::F64,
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

/// The tables of `degrees` at k̂₀ stored in f32 (the f64 tables rounded, Helmholtz CH7.7).
fn tables_f32(k_root: Complex<f64>, degrees: &[usize]) -> HelmholtzTables<f32> {
    HelmholtzTables::build(k_root, degrees, &TableChoice::new(0), &Serial, None)
}

/// [`m2l_finite`] on f32 tables, the input rounded to f32.
fn m2l_finite_f32(tables: &HelmholtzTables<f32>) -> bool {
    let planes = if tables.is_yukawa() { 1 } else { 2 };
    let q = tables.m2l_degree(2);
    let mut scratch = tables.scratch();
    (0..M2L_OFFSET_COUNT).all(|d| {
        let multipole: Vec<f32> = input(q, planes, d as u64)
            .iter()
            .map(|&v| v as f32)
            .collect();
        let mut local = vec![0.0f32; tables.local_planes() * Layout::new(q).len()];
        tables.m2l(2, d, &multipole, planes, &mut local, 1, &mut scratch);
        local.iter().all(|v| v.is_finite())
    })
}

/// [`translations_finite`] on f32 tables.
fn translations_finite_f32(tables: &HelmholtzTables<f32>) -> bool {
    let planes = if tables.real_shifts() { 1 } else { 2 };
    let (q, p) = (tables.m2l_degree(0), tables.m2l_degree(1));
    let mut scratch = tables.scratch();
    let rounded = |v: Vec<f64>| -> Vec<f32> { v.iter().map(|&x| x as f32).collect() };
    (0..OCTANT_COUNT).all(|o| {
        let child = rounded(input(p, planes, o as u64));
        let mut parent = vec![0.0f32; planes * Layout::new(q).len()];
        tables.m2m(0, o, &child, &mut parent, planes, 1, &mut scratch);
        let local = rounded(input(q, planes, 100 + o as u64));
        let mut into = vec![0.0f32; planes * Layout::new(p).len()];
        tables.l2l(1, o, &local, &mut into, planes, 1, &mut scratch);
        parent.iter().chain(&into).all(|v| v.is_finite())
    })
}

/// The largest degree from 0 with `in_range`, by a scan (the predicates are monotone).
fn scan(in_range: impl Fn(usize) -> bool) -> usize {
    let mut q = 0;
    while in_range(q + 1) {
        q += 1;
    }
    q
}

/// CH2.3b's probe (Helmholtz CH7.7, item 2): the f32 M2L tables overflow from q = 18 on level 2
/// at k̂₂ = 10⁻⁶i, 0.01i and 0.3, which `m2l_in_range_for` refuses before the build; at the limit
/// every M2L output of the f32 tables is finite, one above it one is not. Complex k at s = 1 has
/// a higher limit. f64's check is unchanged by the width (`Width::F64`).
#[test]
fn the_f32_m2l_at_its_limit() {
    for (k_level, expected) in [
        (Complex::new(0.0, 1e-6), Some(17)),
        (Complex::new(0.0, 0.01), Some(17)),
        (Complex::new(0.3, 0.0), Some(17)),
        (Complex::new(3.0, 0.5), None),
    ] {
        let limit = scan(|q| m2l_in_range_for(Width::F32, k_level, q));
        println!("k̂₂ = {k_level}: f32 q ≤ {limit}");
        if let Some(expected) = expected {
            assert_eq!(limit, expected, "k̂₂ = {k_level}");
        }
        assert!(limit < m2l_limit(k_level, 400).unwrap());
        let k_root = k_level * 4.0;
        assert!(m2l_finite_f32(&tables_f32(k_root, &[0, 0, limit])));
        assert!(!m2l_finite_f32(&tables_f32(k_root, &[0, 0, limit + 1])));
        for q in [limit, limit + 1, limit + 40] {
            assert_eq!(
                m2l_in_range_for(Width::F64, k_level, q),
                m2l_in_range(k_level, q)
            );
        }
        let error = check_for(Width::F32, k_root, &[0, 0, limit + 1], &[true; 3]).unwrap_err();
        assert_eq!(
            error,
            RangeError {
                level: 2,
                limit: RangeLimit::M2l,
                degree: limit + 1,
                max_degree: Some(limit),
                width: Width::F32,
            }
        );
        println!("{error}");
        assert!(check(k_root, &[0, 0, limit + 1], &[true; 3]).is_ok());
    }
}

/// The f32 translations (Helmholtz CH7.7): the coefficients stay of order one where the power
/// scales' factor is large (Ê of order s_c^q meets it), so the f32 limit is f64's, the factor's
/// overflow, at s_P = 10⁻² and 10⁻⁴ (Yukawa, real and complex k); the f32 tables' M2M and L2L
/// outputs finite at it. At s_P = 1 none at the degrees the FMM uses.
#[test]
fn the_f32_translations_at_their_limit() {
    let root = 3.0_f64.sqrt();
    for (scale, direction) in [
        (1e-2, Complex::new(0.0, 1.0)),
        (1e-4, Complex::new(0.0, 1.0)),
        (1e-2, Complex::new(1.0, 0.0)),
        (1e-3, Complex::new(0.6, 0.8)),
    ] {
        let k_root = direction * (scale / root);
        let child = k_root * 0.5;
        let f64_limit = translation_limit(child, 10_000).unwrap();
        println!("s_P = {scale:e}, k̂₀ = {k_root}: f32 and f64 q ≤ {f64_limit}");
        assert!(translations_in_range_for(Width::F32, child, f64_limit, 3));
        assert!(!translations_in_range_for(
            Width::F32,
            child,
            f64_limit + 1,
            3
        ));
        assert!(translations_finite_f32(&tables_f32(
            k_root,
            &[f64_limit, 3]
        )));
    }
    let k_root = Complex::new(0.0, 1.0);
    assert!(translations_in_range_for(
        Width::F32,
        k_root * 0.5,
        120,
        120
    ));
}

struct ScopedParts;

impl Parts for ScopedParts {
    fn map<R: Send>(&self, n: usize, f: &(dyn Fn(usize) -> R + Sync)) -> Vec<R> {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..n).map(|i| scope.spawn(move || f(i))).collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        })
    }
}

/// `check_for_masked` skips unbuilt translation pairs and M2L levels and produces identical
/// errors under serial and parallel `Parts` (#480).
#[test]
fn masked_range_check_skips_unbuilt_levels_and_matches_in_parallel() {
    // Translation overflow at level 3 (Yukawa κD = 10⁻⁸) and M2L overflow at level 2 (f32 q = 18).
    let k_trans = Complex::new(0.0, 1e-8);
    let trans_limit = translation_limit(k_trans * 0.5_f64.powi(4), 1000).unwrap();
    let deg_trans = [0, 0, 6, trans_limit + 1, 6];
    let err_serial = check_for_masked(
        Width::F64,
        k_trans,
        &deg_trans,
        &[true; 5],
        &[false; 5],
        &Serial,
    )
    .unwrap_err();
    let err_par = check_for_masked(
        Width::F64,
        k_trans,
        &deg_trans,
        &[true; 5],
        &[false; 5],
        &ScopedParts,
    )
    .unwrap_err();
    assert_eq!(err_serial, err_par);
    assert_eq!(err_serial.level, 3);
    assert_eq!(err_serial.limit, RangeLimit::Translations);
    // Skipping level 3's translation mask accepts the degrees.
    assert!(
        check_for_masked(
            Width::F64,
            k_trans,
            &deg_trans,
            &[true, true, true, false, false],
            &[false; 5],
            &ScopedParts,
        )
        .is_ok()
    );

    // f32 translation failure under ScopedParts matches Serial, and simultaneous translation + M2L
    // overflow on level 3 reports Translations before M2l in ascending level order.
    assert!(!m2l_in_range_for_on(
        Width::F32,
        k_trans * 0.5_f64.powi(3),
        deg_trans[3],
        &ScopedParts,
    ));
    let err_f32_trans_s = check_for_masked(
        Width::F32,
        k_trans,
        &deg_trans,
        &[true; 5],
        &[false, false, false, true, false],
        &Serial,
    )
    .unwrap_err();
    let err_f32_trans_p = check_for_masked(
        Width::F32,
        k_trans,
        &deg_trans,
        &[true; 5],
        &[false, false, false, true, false],
        &ScopedParts,
    )
    .unwrap_err();
    assert_eq!(err_f32_trans_s, err_f32_trans_p);
    assert_eq!(err_f32_trans_s.level, 3);
    assert_eq!(err_f32_trans_s.limit, RangeLimit::Translations);
    assert_eq!(err_f32_trans_s.width, Width::F32);

    // f32 M2L overflow on two levels (levels 2 and 3 at k_root = 1.2, q = 18): parallel check
    // matches serial and reports the lowest failing level (level 2); masking level 2 advances to
    // level 3; masking both accepts.
    let k_m2l = Complex::new(1.2, 0.0);
    let k_lvl = k_m2l * 0.25;
    assert!(m2l_in_range_for_on(Width::F32, k_lvl, 17, &ScopedParts));
    assert!(!m2l_in_range_for_on(Width::F32, k_lvl, 18, &ScopedParts));
    let err_s = check_for_masked(
        Width::F32,
        k_m2l,
        &[0, 0, 18, 18],
        &[true; 4],
        &[false, false, true, true],
        &Serial,
    )
    .unwrap_err();
    let err_p = check_for_masked(
        Width::F32,
        k_m2l,
        &[0, 0, 18, 18],
        &[true; 4],
        &[false, false, true, true],
        &ScopedParts,
    )
    .unwrap_err();
    assert_eq!(err_s, err_p);
    assert_eq!(err_s.level, 2);
    assert_eq!(err_s.limit, RangeLimit::M2l);
    assert_eq!(err_s.max_degree, Some(17));
    let err_l3 = check_for_masked(
        Width::F32,
        k_m2l,
        &[0, 0, 18, 18],
        &[true; 4],
        &[false, false, false, true],
        &ScopedParts,
    )
    .unwrap_err();
    assert_eq!(err_l3.level, 3);
    assert_eq!(err_l3.limit, RangeLimit::M2l);
    assert!(
        check_for_masked(
            Width::F32,
            k_m2l,
            &[0, 0, 18, 18],
            &[true; 4],
            &[false; 4],
            &ScopedParts,
        )
        .is_ok()
    );
}
