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
    for bad in [
        "",
        "case 1 2\ncase 1 2",
        "case -1 2",
        "case NaN 2",
        "case 1 inf",
        "other 1 2",
        "case 1",
        "case 1 2 3",
        "case 1 2\nextra 1 2",
    ] {
        assert!(std::panic::catch_unwind(|| check(bad)).is_err(), "{bad}");
    }
}

#[test]
fn comparison_controls() {
    assert!(same(&[1; 8], &[1; 8]));
    assert!(!same(&[0; 8], &[1; 8]) && !same(&[], &[]));
    assert!(floor(1., [4., 0., 1., 1., 0., 0.]));
    assert!(floor(1., [3., 1., 2., 3., 1., 2.]));
    assert!(!floor(1., [3., 1., 2., 3., 1., 1.]));
    assert!(!floor(1., [4., 0., 1., 2., 0., 0.]));
    let mut row = [3., 41., 41., 1., 1., 100., 0., 1., 2., 1.];
    assert!(priced(40, [10_000., 0.], row));
    row[9] = 0.;
    assert!(!priced(40, [10_000., 0.], row));
    row[2] = 40.;
    row[9] = 1.;
    assert!(!priced(40, [10_000., 0.], row));
    assert!(ownership(4, [1., 2., 1., 1., 4., 2.]));
    assert!(!ownership(4, [1., 2., 1., 1., 4., 1.]));
    assert!(!ownership(4, [1., 2., 4., 0., 1., 2.]));
    assert!(historical("//! 2026-01-12") && historical("//! took 1.2 ms"));
    assert!(!historical("//! 3 s ρ²"));
    assert!(within_rcr(1., 1.1) && !within_rcr(1., 1.11));
    assert!(wins(128., 1., 2., 2., 1.));
    assert!(wins(256., 4., 1., 1., 2.));
    assert!(!wins(128., 4., 1., 1., 2.));
    assert!(!wins(64., 1., 1., 1., 1.));
    assert!(spread([10., 13., 13., 9., 10., 13., 13., 11., 12., 13.]));
    assert!(!spread([10., 14., 14., 9., 10., 14., 14., 11., 12., 1.]));
}

#[test]
fn cuda_controls() {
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
    assert!(!check(&table.replace("99 101", "99 120")));
    assert!(!check(&table.replacen("90 90", "104 104", 1)));
    assert!(!check(&table.replacen("256 0", "256 1", 1)));
    assert!(!check(&table.replace(
        "w2-500-99999-1e-6-full 0",
        "w2-500-99999-1e-6-full 2e-6"
    )));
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
            let values = fields
                .map(|s| s.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            assert!(values.iter().all(|x| x.is_finite() && *x >= 0.), "{line}");
            assert!(
                rows.insert(key.to_owned(), values).is_none(),
                "duplicate {key}"
            );
        }
        Self(rows)
    }

    fn take<const N: usize>(&mut self, key: &str) -> [f64; N] {
        self.0
            .remove(key)
            .unwrap_or_else(|| panic!("missing {key}"))
            .try_into()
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
    assert!(
        same(&read(reference), &read(candidate)),
        "{case} {candidate}"
    );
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
    // d1: check_level_counts exports each level's counts beside the
    // independent plan traversal (near, W, X, V pairs, nonempty V rows).
    for case in ["cube", "sphere"] {
        for settings in ["default_builder", "defaults"] {
            identical(
                &format!("check_level_counts-{case}-{settings}"),
                "plan",
                "report",
            );
        }
    }
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_distributed_build() {
    for (scenario, path) in [
        ("check_routing-cube", "tree"),
        ("check_routing-sphere", "tree"),
        ("check_work_cut-blob", "routed-cut"),
    ] {
        for ranks in [1, 2, 4] {
            identical(scenario, "direct-1", &format!("{path}-{ranks}"));
        }
    }
}

fn floor(eps: f64, [iprec, limited, sample, full, sample_excess, full_excess]: [f64; 6]) -> bool {
    let missed = sample > eps || full > eps;
    iprec >= 3.
        && iprec.fract() == 0.
        && limited == if missed { 1. } else { 0. }
        && (missed || iprec > 3.)
        && sample_excess == (sample - eps).max(0.)
        && full_excess == (full - eps).max(0.)
}

#[test]
#[ignore = "pending M1.T3"]
fn m1_complex_floor() {
    let mut rows = Rows::read("A3");
    for eps in [1e-8, 3e-8] {
        // Relative gradient norms against the direct sum, 1000 and all targets.
        assert!(floor(
            eps,
            rows.take(&format!("w1-100000-leaf2-30+1000i-{eps:e}"))
        ));
    }
    rows.finish();
}

// CH4.3b2a: price at the resolving degree, including the residual RCR
// pairs. The two wave coefficients come from the independent fit.
fn priced(cores: usize, [a, b]: [f64; 2], row: [f64; 10]) -> bool {
    let [
        iprec,
        pw,
        form_p,
        sources,
        targets,
        pairs,
        residual,
        waves_s,
        form_s,
        choice,
    ] = row;
    let q = pw + 1.;
    let (conversions, pair, rotation) = if cores == 40 {
        (696. + 8.15 * q, 28.1 + 0.548 * q, 8.4 * q)
    } else {
        (200. + 4.84 * q, 13. + 0.224 * q, 3.2 * q)
    };
    // Common q² factor cancels. 0 waves, 1 form, 2 rotation.
    let wave = (0.36 * sources + 0.64 * targets) * (a + b * q);
    let form = targets * conversions + pairs * pair + residual * rotation;
    let expected = if pairs == 0. || form >= wave {
        0.
    } else if form < (pairs + residual) * rotation {
        1.
    } else {
        2.
    };
    iprec == 3.
        && pw >= 41.
        && pw.fract() == 0.
        && pw == form_p
        && targets > 0.
        && sources > 0.
        && waves_s > 0.
        && form_s > 0.
        && wave > 0.
        && wave.is_finite()
        && form.is_finite()
        && choice == expected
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
        && ratio == shared / private
        && copies == 1.
        && matches!(fallback, 0. | 1.)
        && chosen_copies == if fallback == 1. { ranks as f64 } else { 1. }
}

#[test]
#[ignore = "pending M1.T5"]
fn m1_node_waves() {
    let mut rows = Rows::read("A5");
    for c in HOSTS {
        for ranks in [1, 2, 4, c] {
            for case in ["w3-1000000-1e-8", "w1-1e-6", "w1-1e-8"] {
                let key = format!("{case}-500-{ranks}x{}", c / ranks);
                identical(&key, "private", "shared");
                assert!(ownership(ranks, rows.take(&key)), "{key}");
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
    for w in ["w1", "w2"] {
        for kd in [250, 500, 1000] {
            for layout in ["1x72", "4x18"] {
                check(format!("{w}-{kd}-1e-6-{layout}"));
            }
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
        for n in [100_000, 1_000_000, 10_000_000] {
            let n = if case.starts_with("w2") && n == 100_000 {
                99_999
            } else {
                n
            };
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
    cuda_cases(|key, small, eps| {
        let [a, b, c, d, e, f, build_a, build_b, old, new, sample] = rows.take(&key);
        assert!(
            [a, b, c, d, e, f, build_a, build_b, old, new]
                .iter()
                .all(|&x| x > 0.),
            "{key}"
        );
        let mut base = [a, d, e];
        let t = median(&mut base);
        let ratio = median(&mut [b, c, f]) / t;
        let spread = (base[2] - base[0]) / t;
        assert!(ratio.is_finite() && spread.is_finite());
        gains.push(1. - ratio);
        noise.push(spread);
        allowed &= ratio <= 1.03;
        if old != new {
            allowed &= sample <= eps;
            if small {
                let [full] = rows.take(&format!("{key}-full"));
                allowed &= full <= eps;
            }
        }
    });
    assert_eq!(gains.len(), 54);
    allowed && median(&mut gains) > median(&mut noise)
}

#[test]
#[ignore = "pending M1.T9"]
fn m1_device_leaves() {
    let mut rows = Rows::read("A9");
    // A qualifying rule still needs sign-off. A failed comparison must keep A.
    let [qualified, adopt] = rows.take("decision");
    assert_eq!(qualified, if cuda(&mut rows) { 1. } else { 0. });
    assert!(adopt == 0. || (adopt == 1. && qualified == 1.));
    rows.finish();
}

fn within_rcr(base: f64, new: f64) -> bool {
    new <= 1.1 * base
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
    let Some((_, comment)) = line.split_once("//") else {
        return false;
    };
    let words: Vec<_> = comment
        .split(|c: char| !c.is_alphanumeric() && c != 'µ')
        .filter(|w| !w.is_empty())
        .collect();
    let date = comment.as_bytes().windows(10).any(|s| {
        s.iter().enumerate().all(|(i, c)| {
            if i == 4 || i == 7 {
                *c == b'-'
            } else {
                c.is_ascii_digit()
            }
        })
    });
    // T12 reviews private prose manually. Time budgets and algebraic s
    // (e.g. 3 s ρ²) are not measurements.
    let timing = comment.starts_with('!')
        && !["MIN_BATCH", "BUDGET", "at least"]
            .iter()
            .any(|x| comment.contains(x))
        && words.windows(2).any(|w| {
            w[0].parse::<u64>().is_ok()
                && (matches!(w[1], "ns" | "µs" | "us" | "ms" | "seconds")
                    || (w[1] == "s" && !comment.contains("ρ") && !comment.contains("s rows")))
        });
    date || timing
}

#[test]
#[ignore = "pending M1.T12"]
fn m1_module_docs() {
    let mut bad = Vec::new();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut dirs: Vec<_> = fs::read_dir(root)
        .unwrap()
        .map(Result::unwrap)
        .filter(|e| e.file_name().to_string_lossy().starts_with("tetraleaf-"))
        .map(|e| e.path().join("src"))
        .collect();
    assert!(!dirs.is_empty());
    while let Some(dir) = dirs.pop() {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|x| x == "rs") {
                for (i, line) in fs::read_to_string(&path).unwrap().lines().enumerate() {
                    if historical(line) {
                        bad.push((path.clone(), i + 1));
                    }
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
            for p in [3, 6, 8] {
                for part in "auto dense classes rotation cuda-auto cuda-dense".split_whitespace() {
                    if part.starts_with("cuda") {
                        if c != 72 {
                            continue;
                        }
                    } else if part != "auto" && p != 6 {
                        continue;
                    }
                    for table in ["summary", "kinds"] {
                        check(&format!("{c}-{precision}-{p}-{part}-{table}"));
                    }
                }
            }
        }
        check(&format!("{c}-f64-6-off-summary"));
    }
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_laplace_bits() {
    laplace(|key| identical(key, "main", "branch"));
}

fn spread([a, b, c, d, e, f, g, h, i, j]: [f64; 10]) -> bool {
    let mut base = [a, d, e, h, i];
    let delta = median(&mut [b, c, f, g, j]) - median(&mut base);
    assert!(base[0] > 0. && [b, c, f, g, j].iter().all(|&x| x > 0.));
    delta <= base[4] - base[0]
}

#[test]
#[ignore = "pending M1.T2"]
fn m1_laplace_spread() {
    let mut rows = Rows::read("A14");
    laplace(|key| {
        if !spread(rows.take(key)) {
            assert!(spread(rows.take(&format!("{key}-repeat"))), "{key}");
        }
    });
    for c in HOSTS {
        let [throughput, spike] = rows.take(&format!("{c}-C3S.4"));
        assert!(spike > 0. && throughput >= 0.9 * spike);
    }
    rows.finish();
}
