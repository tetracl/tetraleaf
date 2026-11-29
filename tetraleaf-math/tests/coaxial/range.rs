//! The start column's range (Helmholtz CH2.3b; review 2026-11-19, M13): `m2l_in_range` is true
//! exactly where `CoaxialTable::m2l` builds without panicking on its start column or an entry.

use std::panic::{AssertUnwindSafe, catch_unwind};

use tetraleaf_math::Complex;
use tetraleaf_math::coaxial::{CoaxialTable, m2l_in_range, uses_recursion};

/// A level of half-width 1: the circumradius √3 and the power scale min(|k| √3, 1).
fn level(k: Complex<f64>) -> (f64, f64) {
    let a = 3.0_f64.sqrt();
    (a, (k.norm() * a).min(1.0))
}

/// The largest p_src + p_tgt in range at k and t, searched upward to `cap`.
fn limit(k: Complex<f64>, t: f64, cap: usize) -> Option<usize> {
    let (a, s) = level(k);
    (0..=cap)
        .take_while(|&l| m2l_in_range(k, t, a, s, l, 0))
        .last()
        .filter(|&l| l < cap)
}

/// Whether `CoaxialTable::m2l` panics on these degrees.
fn panics(k: Complex<f64>, t: f64, p_src: usize, p_tgt: usize) -> bool {
    let (a, s) = level(k);
    catch_unwind(AssertUnwindSafe(|| {
        CoaxialTable::m2l(k, t, a, s, p_src, p_tgt);
    }))
    .is_err()
}

#[test]
fn the_start_columns_limit_is_the_builds() {
    // Yukawa and real k below and at s = 1, and complex k, all on the recursion; the nearest
    // (t = 4) and the farthest (t = 2√27) V offsets of a level.
    let cases = [
        Complex::new(0.0, 1e-6),
        Complex::new(0.0, 0.01),
        Complex::new(0.0, 1.0),
        Complex::new(0.0, 10.0),
        Complex::new(0.5, 0.0),
        Complex::new(10.0, 0.0),
        Complex::new(5.0, 1.0),
    ];
    for k in cases {
        let (a, s) = level(k);
        assert!(uses_recursion(k, a));
        for t in [4.0, 2.0 * 27.0_f64.sqrt()] {
            let l = limit(k, t, 1000).unwrap_or_else(|| panic!("no limit at k = {k}, t = {t}"));
            println!("k = {k}, t = {t:.3}, s = {s:.3e}: p_src + p_tgt ≤ {l}");
            // M13's "near 175" at low frequency (s < 1), the nearest offset's limit, and the
            // farther offsets' at most about 40 more; with s = 1 and strong damping (e^{Im z}
            // scales the column) further.
            if s < 1.0 {
                assert!((165..=225).contains(&l), "k = {k}, t = {t}: {l}");
            } else {
                assert!(l >= 165, "k = {k}, t = {t}: {l}");
            }
            // Square and rectangular tables of the same sum share the limit found on (l, 0).
            for (p_src, p_tgt) in [(l / 2, l - l / 2), (l + 1 - l / 2, l / 2)] {
                assert_eq!(
                    m2l_in_range(k, t, a, s, p_src, p_tgt),
                    p_src + p_tgt <= l,
                    "k = {k}, t = {t}, degrees {p_src} → {p_tgt}"
                );
            }
            // At the limit the table builds, finite in every entry; one above it the build
            // panics (on the start column or, from the order-0 column, an entry).
            let (p_src, p_tgt) = (l / 2, l - l / 2);
            let table = CoaxialTable::m2l(k, t, a, s, p_src, p_tgt);
            for m in 0..=p_src.min(p_tgt) {
                for n1 in m..=p_tgt {
                    for n in m..=p_src {
                        let e = table.get(m, n1, n);
                        assert!(
                            e.re.is_finite() && e.im.is_finite(),
                            "k = {k}, t = {t}: entry ({m}, {n1}, {n}) = {e}"
                        );
                    }
                }
            }
            assert!(!panics(k, t, l, 0), "k = {k}, t = {t}: {l} panics");
            assert!(panics(k, t, l + 1, 0), "k = {k}, t = {t}: {} builds", l + 1);
            assert!(panics(k, t, p_src + 1, p_tgt), "k = {k}, t = {t}");
        }
    }
}

#[test]
fn the_projection_has_no_start_column() {
    // Re(k) a above the recursion's limit: the projection, in range at any degree.
    let k = Complex::new(30.0, 0.0);
    let (a, s) = level(k);
    assert!(!uses_recursion(k, a));
    assert!(m2l_in_range(k, 4.0, a, s, 500, 500));
}

#[test]
#[should_panic(expected = "0 < a < t")]
fn the_range_panics_as_the_build_on_its_other_arguments() {
    m2l_in_range(Complex::new(1.0, 0.0), 1.0, 2.0, 1.0, 4, 4);
}
