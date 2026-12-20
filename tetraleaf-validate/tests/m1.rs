//! M1 acceptance. The harness writes one whitespace table per criterion in M1_RESULTS.
//! A line is the complete case key followed by the columns destructured at its use.
//! MPI scenarios export observations separately. This executable never starts MPI.

use std::{collections::BTreeMap, fs, path::PathBuf};

#[test]
fn summary_controls() {
    let check = |text: &str| {
        let mut rows = Rows::parse(text);
        let _: [f64; 2] = rows.take("case");
        rows.finish();
    };
    check("case 1 2");
    let corrupt = "|case 1 2\ncase 1 2|case -1 2|case abc 2|case NaN 2|case 1 inf|other 1 2|case 1\
                   |case 1 2 3|case 1 2\nextra 1 2";
    for bad in corrupt.split('|') {
        assert!(std::panic::catch_unwind(|| check(bad)).is_err(), "{bad}");
    }
}

#[test]
fn comparison_controls() {
    assert!(!same(&[1; 4], &[1; 4]));
    assert!(floor(1., [3., 0., 1., 1., 0., 0.]));
    assert!(!floor(1., [4., 1., 2., 2., 1., 1.]));
    assert!(same(&[1; 8], &[1; 8]));
    assert!(!same(&[0; 8], &[1; 8]) && !same(&[], &[]));
    assert!(floor(1., [4., 0., 1., 1., 0., 0.]));
    assert!(floor(1., [3., 1., 2., 3., 1., 2.]));
    assert!(!floor(1., [3., 1., 2., 3., 1., 1.]));
    assert!(!floor(1., [4., 0., 1., 2., 0., 0.]));
    assert!(!floor(1., [4., 1., 1., 2., 0., 1.]));
    assert!(!floor(1., [4., 1., 2., 1., 1., 0.]));
    assert!(!floor(1., [3., 1., 2., 3., 0., 2.]));
    let mut row = [3., 41., 41., 1., 1., 100., 0., 1., 1., 2., 1.];
    assert!(priced(40, [10_000., 0.], row));
    row[10] = 0.;
    assert!(!priced(40, [10_000., 0.], row));
    row[2] = 40.;
    row[10] = 1.;
    assert!(!priced(40, [10_000., 0.], row));
    let residual = [3., 41., 41., 1., 1., 0., 1., 1., 1., 2., 2.];
    assert!(priced(40, [100_000., 0.], residual));
    assert!(ownership(4, [1., 2., 1., 1., 4., 2.]));
    assert!(!ownership(4, [1., 2., 1., 1., 4., 1.]));
    assert!(!ownership(4, [1., 2., 4., 0., 1., 2.]));
    assert!(historical("//! 2026-01-12") && historical("//! took 1.2 ms"));
    assert!(!historical(
        "//! 3 s ρ² and §3.15's rank 0's layout and 1/s and 24, s = 1"
    ));
    assert!(!historical("/// tuning_budget: 10 s") && !historical("//! phase-4s-t9"));
    assert!(historical("/// took 12ms") && historical("//! 8 μs"));
    assert!(historical("// took 1.2 ms (at least twice as fast)"));
    assert!(historical("/*! (took 1.2 s) */") && historical("//! took 14 s + setup"));
    assert!(historical("/// tuning_budget: 10 s, took 1e3 ms"));
    assert!(!historical(
        r#"let url = "https://example.com/2026-01-12";"#
    ));
    assert!(within_rcr(1., 1.1) && !within_rcr(1., 1.11));
    assert!(wins(128., 1., 2., 2., 1.));
    assert!(wins(256., 4., 1., 1., 2.));
    assert!(!wins(128., 4., 1., 1., 2.));
    assert!(!wins(64., 1., 1., 1., 1.));
    assert!(!floor(1., [2., 0., 1., 1., 0., 0.]));
    assert!(!ownership(4, [1., 2., 1., 1., 1., 2.]));
    assert!(!ownership(4, [1., 2., 1., 2., 1., 2.]));
    let slow = "1 2 2 1 1 2 2 1 1 2";
    let first = || d9(&mut Rows::parse(&format!("case {slow}")), "case");
    assert!(std::panic::catch_unwind(first).is_err());
    let mut rows = Rows::parse(&format!("case {slow}\ncase-repeat {slow}"));
    assert!(!d9(&mut rows, "case"));
    assert!(throughput([9., 10.]) && !throughput([8., 10.]));
    assert!(spread([10., 13., 13., 9., 10., 13., 13., 11., 12., 13.]));
    assert!(!spread([10., 14., 14., 9., 10., 14., 14., 11., 12., 1.]));
}

#[test]
fn cuda_controls() {
    assert!(decision(false, [0., 0.]) && !decision(false, [0., 1.]));
    assert!(!decision(true, [0., 0.]));
    let mut table = String::new();
    cuda_cases(|key, small, _| {
        table.push_str(&format!("{key} 100 90 90 99 101 90 1 1 128 256 0\n"));
        if small {
            table.push_str(&format!("{key}-full 0\n"));
        }
    });
    let check = |data: &str| {
        let mut rows = Rows::parse(data);
        let pass = cuda(&mut rows);
        rows.finish();
        pass
    };
    assert!(check(&table));
    let unchanged: Vec<_> = table.lines().filter(|l| !l.contains("-full")).collect();
    let unchanged = unchanged.join("\n");
    let noop = unchanged.replace("128 256", "128 128");
    assert!(std::panic::catch_unwind(|| decision(check(&noop), [0., 0.])).is_err());
    assert!(!check(&table.replace("99 101", "99 120")));
    assert!(!check(&table.replacen("90 90", "104 104", 1)));
    assert!(!check(&table.replacen("256 0", "256 1", 1)));
    let key = "w2-500-99999-1e-6-full";
    assert!(!check(
        &table.replace(&format!("{key} 0"), &format!("{key} 2e-6"))
    ));
}

struct Rows(BTreeMap<String, Vec<f64>>);

fn results(name: &str) -> PathBuf {
    PathBuf::from(std::env::var_os("M1_RESULTS").expect("missing M1_RESULTS")).join(name)
}

impl Rows {
    fn read(id: &str) -> Self {
        Self::parse(&fs::read_to_string(results(id)).unwrap())
    }

    fn parse(text: &str) -> Self {
        let mut rows = BTreeMap::new();
        for line in text.lines() {
            let mut fields = line.split_whitespace();
            let key = fields.next().unwrap();
            let values: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
            assert!(values.iter().all(|x| x.is_finite() && *x >= 0.), "{line}");
            let prior = rows.insert(key.to_owned(), values);
            assert!(prior.is_none(), "duplicate {key}");
        }
        Self(rows)
    }

    fn take<const N: usize>(&mut self, key: &str) -> [f64; N] {
        let row = self
            .0
            .remove(key)
            .unwrap_or_else(|| panic!("missing {key}"));
        row.try_into()
            .unwrap_or_else(|v| panic!("{key} needs {N} fields, got {v:?}"))
    }

    fn finish(self) {
        assert!(self.0.is_empty(), "unexpected rows {:?}", self.0.keys());
    }
}

// Raw u64 words in original point order (CONVENTIONS §3.13, §3.15), never
// rounded fields or aggregate checksums. Compare one vector at a time.
fn identical(case: &str, reference: &str, candidate: &str) {
    let read = |side| {
        fs::read(results(&format!("{case}.{side}")))
            .unwrap_or_else(|e| panic!("{case}.{side}: {e}"))
    };
    assert!(same(&read(reference), &read(candidate)), "{case}");
}

fn same(a: &[u8], b: &[u8]) -> bool {
    !a.is_empty() && a.len().is_multiple_of(8) && a == b
}

const HOSTS: [usize; 2] = [40, 72]; // AVX-512, NEON
const EPS: [&str; 2] = ["1e-6", "1e-8"];
const GROUP_B: &str = "w1-100 w1-500 w2-100 w2-500 w3-100 w3u-200 cube-10 clus-10 dp-w1-100";

#[test]
#[ignore = "pending M1.T1"]
fn m1_cost_model() {
    use tetraleaf_exec::fmm::OperatorKind::{M2l, P2m};
    use tetraleaf_exec::helmholtz::rules::{helmholtz_costs, helmholtz_costs_for};
    use tetraleaf_exec::helmholtz::{LevelM2l, LevelWork, WavenumberKind::Yukawa};
    use tetraleaf_exec::operator::Isa::{Avx2, Avx512, Neon};

    // CHA.7d2-d5. Prices in ns, q=10. Group D §8 and group C §7.
    let level = |v_boxes| LevelWork {
        degree: 9,
        translation: 9,
        m2l: LevelM2l::Diagonal { share: 1. },
        skipped: [false; 8],
        v_boxes,
    };
    let cost = helmholtz_costs(Avx512).level_costs(&[level(1)], true)[0];
    assert_eq!(cost.alpha[P2m as usize], 247.852 + 1.92976 * 10. * 10.);
    for (isa, real, yukawa) in [
        (Avx512, 4.58016, 3.33375),
        (Avx2, 9.37744, 7.382),
        (Neon, 11.2386, 7.72498),
    ] {
        assert_eq!(helmholtz_costs(isa).p2p, real);
        assert_eq!(helmholtz_costs_for(isa, Yukawa).p2p, yukawa);
    }
    for (boxes, extra) in [(17643, 0.), (17644, 10.4363)] {
        let cost = helmholtz_costs(Neon).level_costs(&[level(boxes)], true)[0];
        assert_eq!(
            cost.alpha[M2l as usize],
            100. * (3.56835 + 0.228665 * 10.) + extra * 10. * 10.
        );
    }
    // d1/d2: export all levels' counts and HelmholtzReport::level_costs
    // beside plan traversal and hand-priced units (8 kinds, box and call).
    for case in ["cube", "sphere"] {
        for settings in ["default_builder", "defaults"] {
            let key = format!("check_level_counts-{case}-{settings}");
            identical(&key, "plan", "report");
            identical(&key, "hand-prices", "level-costs");
        }
    }
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_distributed_build() {
    let route = |scenario: &str, path: &str| {
        for ranks in [1, 2, 4] {
            identical(scenario, "direct-1", &format!("{path}-{ranks}"));
        }
    };
    route("check_routing-cube", "tree");
    route("check_routing-sphere", "tree");
    route("check_work_cut-blob", "routed-cut");
}

fn floor(eps: f64, [iprec, limited, sample, full, sample_excess, full_excess]: [f64; 6]) -> bool {
    let missed = sample > eps || full > eps;
    iprec >= 3.
        && iprec.fract() == 0.
        && limited == if missed { 1. } else { 0. }
        && (iprec == 3. || !missed) // A limitation reports the retained iprec 3 result.
        && sample_excess == (sample - eps).max(0.)
        && full_excess == (full - eps).max(0.)
}

// CONVENTIONS §3.15. At z = 1 the angular average is exact.
// Isolate the retained radial error on the stress case's levels 6 and 7.
#[test]
fn complex_floor_axial_gradient() {
    use tetraleaf_math::Complex;
    use tetraleaf_ref::helmholtz::p2p::direct_sum;
    use tetraleaf_tables::helmholtz::plane_wave::{Precision, Quadrature};

    let kappa = Complex::new(0.46875339592216536, 15.625113197405512);
    for (k, domain, interval) in [
        (kappa, 259, 3.895e-5..3.905e-5),
        (kappa * 0.5, 212, 5.575e-10..5.585e-10),
    ] {
        let q = Quadrature::new(k, Precision::Iprec3).unwrap();
        assert_eq!(q.domain(), domain);
        let axial: Complex<f64> = q
            .lambda()
            .iter()
            .zip(q.weights())
            .map(|(&l, &w)| -l * w * (-l).exp())
            .sum();
        let zero = Complex::default();
        let mut gradient = [[zero; 3]];
        direct_sum(
            k,
            &[[0.; 3]],
            &[Complex::new(1., 0.)],
            &[[0., 0., 1.]],
            &mut [zero],
            Some(&mut gradient),
        );
        let exact = gradient[0][2];
        let relative = (axial - exact).norm() / exact.norm();
        // Rounding intervals of the reported three significant digits.
        assert!(interval.contains(&relative), "{domain}: {relative:e}");
    }
}

// The large-λ tail of the rejected domain 212 refinement increases the
// corner error even as the axial derivative improves (CONVENTIONS §3.15).
#[test]
fn complex_floor_corner() {
    use tetraleaf_math::{Complex, Layout};
    use tetraleaf_ref::{
        Frame,
        helmholtz::{Level, Workspace, leaf, p2p::direct_sum},
    };
    use tetraleaf_tables::{
        geometry::m2l_offsets,
        helmholtz::plane_wave::{Precision, Quadrature, pair::PlaneWaveLevel},
    };

    let k = Complex::new(0.15, 1.25 * std::f64::consts::PI);
    let level = Level::new(k, 1.);
    let q = Quadrature::new(k * 2., Precision::Iprec3).unwrap();
    assert_eq!(q.domain(), 212);
    let offset = m2l_offsets().iter().position(|&d| d == [0, 0, 2]).unwrap();
    let source = [[1.; 3]];
    let target = [[1., 1., 3.]];
    let charge = [Complex::new(1., 0.)];
    let mut exact = [Complex::default()];
    direct_sum(k, &source, &charge, &target, &mut exact, None);
    // Bound the retained errors with room for platform rounding. At p=32
    // the rejected rule exceeds the bound by more than a factor of 14.
    for (p, limit) in [(28, 9.795e-4), (32, 4e-5), (35, 1.585e-6)] {
        let mut ws = Workspace::new(p);
        let mut m = vec![0.; 2 * Layout::new(p).len()];
        let mut l = vec![0.; m.len()];
        leaf::p2m(
            p,
            &level,
            &Frame::new([0.; 3], 1.),
            &source,
            &charge,
            &mut ws,
            &mut m,
        );
        let waves = PlaneWaveLevel::new(k, p, &q);
        waves.m2l_of_offset(offset, &m, 2, &mut l, &mut waves.scratch());
        let mut value = [Complex::default()];
        leaf::l2p(
            p,
            &level,
            &Frame::new([0., 0., 4.], 1.),
            &l,
            &target,
            &mut ws,
            &mut value,
            None,
        );
        let error = (value[0] - exact[0]).norm() / exact[0].norm();
        assert!(error < limit, "p={p}: {error:e}");
    }
}

fn check_complex_floor(mut rows: Rows) {
    // The positive excesses published in helmholtz-ch6-1j.md, independent
    // of the input file. floor also recomputes both from the measured norms.
    for (eps, reported) in [
        (1e-8, [2.136486500025269e-8, 1.7528548411681464e-8]),
        (3e-8, [1.3188761705463652e-9, 0.]),
    ] {
        let key = format!("w1-100000-leaf2-30+1000i-{eps:e}");
        let row = rows.take(&key);
        assert!(floor(eps, row), "{key} {row:?}");
        assert_eq!(row[..2], [3., 1.], "{key} retained limit");
        assert!(row[2] > eps, "{key} sample");
        assert_eq!(row[3] > eps, eps == 1e-8, "{key} full");
        assert_eq!(row[4..], reported, "{key} reported excess");
    }
    rows.finish();
}

#[test]
fn m1_complex_floor() {
    use tetraleaf_math::Complex;
    use tetraleaf_tables::helmholtz::plane_wave::{Precision, Quadrature};

    // Check the active level-7 quadrature against the measured wave count.
    let kappa = Complex::new(0.23437669796108268, 7.812556598702756);
    let q = Quadrature::new(kappa, Precision::Iprec3).unwrap();
    assert_eq!((q.domain(), q.nodes(), q.wave_count()), (212, 26, 2327));

    // Require the AVX-512 observations at runtime even in ordinary CI.
    // External measurements are an additional independent comparison.
    let file = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1/A3");
    check_complex_floor(Rows::parse(&fs::read_to_string(file).unwrap()));
    if std::env::var_os("M1_RESULTS").is_some() {
        check_complex_floor(Rows::read("A3"));
    }
}

#[test]
#[ignore = "AVX-512 gate requires fresh M1_RESULTS from the complex_floor example"]
fn complex_floor_live() {
    // The explicit verification command must fail even if the variable is omitted.
    check_complex_floor(Rows::read("A3"));
}

// CH4.3b2a: price at the resolving degree, including the residual RCR
// pairs. The two wave coefficients come from the independent fit.
fn priced(cores: usize, [a, b]: [f64; 2], row: [f64; 11]) -> bool {
    use tetraleaf_exec::helmholtz::rules::{
        DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, PLANE_WAVE_SOURCE_SHARE,
    };
    // Require both forced trials. The prediction alone determines the choice.
    // s/t count sources/targets, d/r count diagonal/residual pairs.
    let [ip, pw, p, s, t, d, r, classes, wt, ft, choice] = row;
    let costs = match cores {
        40 => DIAGONAL_COSTS_X86,
        72 => DIAGONAL_COSTS_NEON,
        _ => return false,
    };
    let q = pw + 1.;
    let unit = |[a, b]: [f64; 2]| a * q * q + b * q * q * q;
    let share = PLANE_WAVE_SOURCE_SHARE;
    let wave = (share * s + (1. - share) * t) * unit([a, b]);
    let form =
        t * (unit(costs.s2f) + unit(costs.f2r)) + d * unit(costs.pair) + r * unit(costs.rotation);
    let rcr = (d + r) * unit(costs.rotation);
    // 0 waves, 1 form, 2 rotation. Eligible classes may contain no pairs.
    let expected = match () {
        _ if classes == 0. || form >= wave => 0.,
        _ if form < rcr => 1.,
        _ => 2.,
    };
    let counts = [pw, s, t, d, r, classes].iter().all(|x| x.fract() == 0.);
    let valid = [wave, form, rcr, wt, ft, s, t]
        .iter()
        .all(|&x| x > 0. && x.is_finite());
    let degrees = ip == 3. && pw >= 41. && p == pw;
    counts && valid && degrees && (classes > 0. || d == 0.) && choice == expected
}

#[test]
#[ignore = "pending M1.T4"]
fn m1_wave_choice() {
    let mut rows = Rows::read("A4");
    for c in HOSTS {
        let fit = rows.take(&format!("fit-{c}"));
        for ranks in [1, c] {
            for eps in ["1e-7", "1e-8"] {
                let key = format!("w3-1000000-500-L4-{eps}-{ranks}x{}", c / ranks);
                assert!(priced(c, fit, rows.take(&key)), "{key}");
            }
        }
    }
    rows.finish();
}

// Compare both trials even when the chosen policy keeps private copies.
fn ownership(ranks: usize, row: [f64; 6]) -> bool {
    let [private, shared, copies, fallback, chosen_copies, ratio] = row;
    private > 0.
        && shared > 0.
        && ratio.to_bits().abs_diff((shared / private).to_bits()) <= 1
        && (shared / private).is_finite()
        && copies == 1.
        && matches!(fallback, 0. | 1.)
        && chosen_copies == if fallback == 1. { ranks as f64 } else { 1. }
}

#[test]
#[ignore = "pending M1.T5"]
fn m1_node_waves() {
    let mut rows = Rows::read("A5");
    for c in HOSTS {
        let [policy] = rows.take(&format!("fallback-{c}"));
        for ranks in [1, 2, 4, c] {
            for case in ["w3-1000000-1e-8", "w1-1e-6", "w1-1e-8"] {
                let key = format!("{case}-500-{ranks}x{}", c / ranks);
                identical(&key, "private", "shared");
                let row = rows.take(&key);
                assert!(row[3] == policy && ownership(ranks, row), "{key}");
            }
        }
    }
    rows.finish();
}

#[test]
#[ignore = "pending M1.T6"]
fn m1_first_touch() {
    for layout in ["1x40", "2x20"] {
        for eps in EPS {
            for build in ["2", "3", "4"] {
                identical(&format!("w3-1000000-200-{eps}-{layout}"), "1", build);
            }
        }
    }
}

#[test]
#[ignore = "pending M1.T7"]
fn m1_point_order() {
    for case in GROUP_B.split_whitespace() {
        for eps in ["1e-3", "1e-6", "1e-8"] {
            identical(&format!("{case}-{eps}-point-order"), "serial", "cuda-1x72");
        }
    }
}

fn wins(winner: f64, build128: f64, eval128: f64, build256: f64, eval256: f64) -> bool {
    let (a, b) = (build128 + eval128, build256 + eval256);
    [build128, eval128, build256, eval256]
        .iter()
        .all(|&x| x > 0.)
        && a.is_finite()
        && b.is_finite()
        && ((winner == 128. && a <= b) || (winner == 256. && b <= a))
}

#[test]
#[ignore = "pending M1.T8"]
fn m1_host_leaves() {
    let mut rows = Rows::read("A8");
    let mut check = |key: String| {
        let [winner, a, b, c, d] = rows.take(&key);
        assert!(wins(winner, a, b, c, d), "{key}");
    };
    for case in "w1-250 w1-500 w1-1000 w2-250 w2-500 w2-1000".split_whitespace() {
        for layout in ["1x72", "4x18"] {
            check(format!("{case}-1e-6-{layout}"));
        }
    }
    let matrix = "w1-10 w1-30 w1-100 w3-10 w3-30 cube-1 cube-10 cube-100
        sphere-1 sphere-10 sphere-100 plum-1 plum-10 plum-100 clus-1 clus-10 clus-100";
    for case in matrix.split_whitespace() {
        for eps in ["1e-3", "1e-6", "1e-8"] {
            check(format!("ch4.0d3-{case}-{eps}-1x72"));
        }
    }
    rows.finish();
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let m = values.len() / 2;
    values[(values.len() - 1) / 2].midpoint(values[m])
}

// Launch order A B B A A B, with separate build medians. Errors are
// maxima over potential and gradient. Full-target errors only for small N.
fn cuda_cases(mut visit: impl FnMut(String, bool, f64)) {
    for case in GROUP_B.split_whitespace() {
        let small = if case.starts_with("w2") {
            99_999
        } else {
            100_000
        };
        for n in [small, 1_000_000, 10_000_000] {
            for eps in [1e-3, 1e-6] {
                let key = format!("{case}-{n}-{eps:e}");
                visit(key, n <= 100_000, eps);
            }
        }
    }
}

fn cuda(rows: &mut Rows) -> bool {
    let mut gains = Vec::new();
    let mut noise = Vec::new();
    let mut allowed = true;
    let mut changed = false;
    cuda_cases(|key, small, eps| {
        let [a, b, c, d, e, f, build_a, build_b, old, new, sample] = rows.take(&key);
        let positive = [a, b, c, d, e, f, build_a, build_b, old, new];
        assert!(positive.iter().all(|&x| x > 0.), "{key}");
        let mut base = [a, d, e];
        let t = median(&mut base);
        let ratio = median(&mut [b, c, f]) / t;
        let spread = (base[2] - base[0]) / t;
        assert!(ratio.is_finite() && spread.is_finite());
        gains.push(1. - ratio);
        noise.push(spread);
        allowed &= ratio <= 1.03;
        assert!(old.fract() == 0. && new.fract() == 0.);
        if old != new {
            changed = true;
            allowed &= sample <= eps;
            if small {
                let [full] = rows.take(&format!("{key}-full"));
                allowed &= full <= eps;
            }
        }
    });
    assert_eq!(gains.len(), 54);
    assert!(changed, "confirmation must exercise a distinct candidate");
    allowed && median(&mut gains) > median(&mut noise)
}

fn decision(pass: bool, [qualified, adopt]: [f64; 2]) -> bool {
    qualified == f64::from(pass) && (adopt == 0. || (adopt == 1. && pass))
}

#[test]
#[ignore = "pending M1.T9"]
fn m1_device_leaves() {
    let mut rows = Rows::read("A9");
    // A qualifying rule still needs sign-off. A failed comparison must keep A.
    assert!(decision(cuda(&mut rows), rows.take("decision")));
    rows.finish();
}

fn within_rcr(base: f64, new: f64) -> bool {
    (1.1 * base).is_finite() && new <= 1.1 * base
}

#[test]
#[ignore = "pending M1.T10"]
fn m1_rcr_pairs() {
    let mut rows = Rows::read("A10");
    for c in HOSTS {
        let key = format!("w1-500-L2-p131-{c}");
        identical(&key, "scalar", "batched");
        for field in ["potential", "gradient"] {
            let [base, new] = rows.take(&format!("{key}-{field}"));
            assert!(within_rcr(base, new), "{key}-{field}");
        }
    }
    rows.finish();
}

#[test]
#[ignore = "pending M1.T11"]
fn m1_vector_translations() {
    for c in HOSTS {
        for case in ["v8-w1-500", "v8-w3-100"] {
            for eps in EPS {
                for v in 0..8 {
                    identical(&format!("{case}-{eps}-{c}-{v}"), "single", "batch");
                }
            }
        }
    }
}

fn historical(line: &str) -> bool {
    let line = line.trim_start();
    let Some(comment) = line.strip_prefix("//").or_else(|| line.strip_prefix("/*")) else {
        return false;
    };
    let digits = comment.replace(|c: char| c.is_ascii_digit(), "0");
    let date = digits.contains("0000-00-00");
    // Keep punctuation significant ("3.15's", "1/s") and skip algebraic s.
    let limits = "at least ~BUDGET`] (~MIN_BATCH`] (~budget ~default ~phase-";
    let timing = |(i, _): (usize, &str)| {
        let after = comment[i + 1..].trim_start();
        let unit = after.split(|c: char| !c.is_alphanumeric()).next().unwrap();
        let prior = comment[..=i].trim_end_matches(|c: char| c.is_ascii_digit() || c == '.');
        let suffix = |list: &str| list.split('~').any(|s| prior.ends_with(s));
        let label = prior.ends_with(char::is_alphabetic) && !prior.ends_with(['e', 'E']);
        if label || suffix(limits) || suffix("tuning_budget: ~tuning_budget`]: ~tuning_budget) | ")
        {
            return false;
        }
        if prior.starts_with(" Calibration:")
            || after.starts_with("ms per ") && comment.ends_with("after the calibration.")
        {
            return false;
        }
        let scalar = after.starts_with("s)")
            && (prior.ends_with("/(") || after.starts_with("s) ρ") || after.starts_with("s) /"));
        let algebra = scalar
            || ["s ρ", "s rows", "s columns", "s + s²"]
                .iter()
                .any(|s| after.starts_with(s));
        !algebra && matches!(unit, "ns" | "µs" | "μs" | "us" | "ms" | "s" | "seconds")
    };
    date || comment
        .match_indices(|c: char| c.is_ascii_digit())
        .any(timing)
}

#[test]
#[ignore = "pending M1.T12"]
fn m1_module_docs() {
    let mut bad = Vec::new();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
    let entries = fs::read_dir(root).unwrap().map(Result::unwrap);
    let sources = entries.filter(|e| e.file_name().to_string_lossy().starts_with("tetraleaf-"));
    let src = sources.map(|e| e.path().join("src"));
    let mut dirs: Vec<_> = src.filter(|p| p.is_dir()).collect();
    assert!(!dirs.is_empty());
    while let Some(dir) = dirs.pop() {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|x| x == "rs") {
                let text = fs::read_to_string(&path).unwrap();
                for (i, line) in text.lines().enumerate().filter(|(_, l)| historical(l)) {
                    bad.push((path.clone(), i + 1, line.to_owned()));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

// cha-7c-d9 and group-a-anchor. Kinds off only has a summary.
fn laplace(mut check: impl FnMut(&str)) {
    for c in HOSTS {
        for precision in ["f32", "f64"] {
            let host = "3-auto 6-auto 8-auto 6-dense 6-classes 6-rotation";
            let gpu = "3-cuda-auto 6-cuda-auto 8-cuda-auto 3-cuda-dense 6-cuda-dense 8-cuda-dense";
            let device = if c == 72 { gpu } else { "" };
            for part in host.split_whitespace().chain(device.split_whitespace()) {
                for table in ["summary", "kinds"] {
                    check(&format!("{c}-{precision}-{part}-{table}"));
                }
            }
        }
        check(&format!("{c}-f64-6-off-summary"));
    }
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_laplace_bits() {
    let compare = |key: &str| identical(key, "main", "branch");
    laplace(compare);
    for suite in ["mpi_exec", "mpi_threading", "invariance"] {
        for ranks in [1, 2, 4, 8] {
            compare(&format!("{suite}-{ranks}"));
        }
    }
}

fn spread([a, b, c, d, e, f, g, h, i, j]: [f64; 10]) -> bool {
    let mut base = [a, d, e, h, i];
    let delta = median(&mut [b, c, f, g, j]) - median(&mut base);
    assert!(base[0] > 0. && [b, c, f, g, j].iter().all(|&x| x > 0.));
    delta <= base[4] - base[0]
}

fn d9(rows: &mut Rows, key: &str) -> bool {
    spread(rows.take(key)) || spread(rows.take(&format!("{key}-repeat")))
}

fn throughput([actual, spike]: [f64; 2]) -> bool {
    spike > 0. && actual >= 0.9 * spike
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_laplace_spread() {
    let mut rows = Rows::read("A14");
    laplace(|key| assert!(d9(&mut rows, key), "{key}"));
    for c in HOSTS {
        for kind in ["f32-pot", "f32-grad", "f64-pot", "f64-grad"] {
            assert!(throughput(rows.take(&format!("{c}-C3S.4-{kind}"))));
        }
    }
    rows.finish();
}
